import { nthRoot } from "../prototypes/integer-factorization/math.ts";
import {
  rational,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

// Directed fixed-point arithmetic. The integers are endpoints divided by 2^160.
const unit = 1n << 160n;
type Box = readonly [bigint, bigint];
const floor = (n: bigint, d: bigint) => n / d - (n % d < 0n ? 1n : 0n);
const ceil = (n: bigint, d: bigint) => -floor(-n, d);
const min = (a: bigint, b: bigint) => (a < b ? a : b);
const max = (a: bigint, b: bigint) => (a > b ? a : b);
const abs = (n: bigint) => (n < 0n ? -n : n);
const neg = ([a, b]: Box): Box => [-b, -a];
const add = ([a, b]: Box, [c, d]: Box): Box => [a + c, b + d];
const rescale = ([a, b]: Box, k: bigint): Box =>
  k < 0n ? [b * k, a * k] : [a * k, b * k];
const divide = ([a, b]: Box, d: bigint): Box => [floor(a, d), ceil(b, d)];
function mul([a, b]: Box, [c, d]: Box): Box {
  const values = [a * c, a * d, b * c, b * d];
  return [floor(values.reduce(min), unit), ceil(values.reduce(max), unit)];
}
const enclose = ([a, d]: Rational): Box => [
  floor(a * unit, d),
  ceil(a * unit, d),
];
function binary64(n: number): Rational | undefined {
  if (!Number.isFinite(n)) return;
  const buf = new DataView(new ArrayBuffer(8));
  buf.setFloat64(0, n);
  const bits = buf.getBigUint64(0),
    exp = Number((bits >> 52n) & 2047n);
  const significand = (bits & ((1n << 52n) - 1n)) + (exp ? 1n << 52n : 0n);
  const shift = Math.max(1, exp) - 1075;
  return rational(
    (bits >> 63n ? -1n : 1n) * significand * (1n << BigInt(Math.max(0, shift))),
    1n << BigInt(Math.max(0, -shift)),
  );
}
function literal(f: unknown): Rational | undefined {
  if (typeof f === "number") return binary64(f);
  if (
    !f ||
    typeof f !== "object" ||
    Object.keys(f).length !== 1 ||
    !("num" in f) ||
    typeof f.num !== "string"
  )
    return;
  const m = /^(-?)(\d{1,256})(?:\.(\d{1,256}))?(?:[eE]([+-]?\d{1,3}))?$/.exec(
    f.num,
  );
  if (!m) return;
  const shift = Number(m[4] ?? 0) - (m[3]?.length ?? 0);
  return rational(
    BigInt(m[1] + m[2] + (m[3] ?? "")) * 10n ** BigInt(Math.max(0, shift)),
    10n ** BigInt(Math.max(0, -shift)),
  );
}
function arctanInverse(q: bigint): Box {
  let sum: Box = [0n, 0n],
    power = q;
  for (let j = 0; ; j++, power *= q * q) {
    const term = divide([unit, unit], BigInt(2 * j + 1) * power);
    if (term[1] <= 1n) return add(sum, j % 2 ? [-term[1], 0n] : [0n, term[1]]);
    sum = add(sum, j % 2 ? neg(term) : term);
  }
}
// π/2 = 8 atan(1/5) − 2 atan(1/239).
const halfPi = add(
  rescale(arctanInverse(5n), 8n),
  rescale(arctanInverse(239n), -2n),
);
function trig(box: Box, cosine: boolean): Box {
  const k = floor(box[0] + box[1] + halfPi[0], 2n * halfPi[0]);
  const [a, b] = add(box, neg(rescale(halfPi, k)));
  const mid = (a + b) / 2n,
    width = max(mid - a, b - mid);
  if (abs(mid) > unit || width >= unit) return [-unit, unit];
  const quadrant = Number((((k + (cosine ? 1n : 0n)) % 4n) + 4n) % 4n);
  const even = quadrant % 2 === 1,
    x: Box = [mid, mid],
    square = mul(x, x);
  let term: Box = even ? [unit, unit] : x,
    sum = term;
  for (let n = even ? 0 : 1; ; n += 2) {
    term = neg(divide(mul(term, square), BigInt((n + 1) * (n + 2))));
    const error = max(abs(term[0]), abs(term[1]));
    if (error <= 2n) {
      const pad = width + error;
      const enclosure: Box = [
        max(-unit, sum[0] - pad),
        min(unit, sum[1] + pad),
      ];
      return quadrant >= 2 ? neg(enclosure) : enclosure;
    }
    sum = add(sum, term);
  }
}
export const evaluationAccuracy = {
  argumentEncoding: "IEEE-754 binary64",
  absolute: "1/10000000000",
  relative: "1/100000000",
  measure: "absolute error <= absolute + relative * abs(exact value)",
} as const;
// Fold subtrees independent of the varying coordinates once for a batch.
function prepareEvaluation(tree: unknown, fixed: Record<string, number>) {
  type At = Record<string, number>;
  type Node = Box | ((at: At) => Box | undefined);
  const cache = new Map<string, Box>();
  function wave(a: Box, cosine: boolean) {
    const key = Number(cosine) + ":" + a[0] + ":" + a[1];
    const old = cache.get(key);
    if (old) return old;
    const b = trig(a, cosine);
    if (cache.size < 8192) cache.set(key, b);
    return b;
  }
  function compile(f: unknown): Node | undefined {
    if (
      typeof f === "number" ||
      (typeof f === "string" && Object.hasOwn(fixed, f))
    ) {
      const q = binary64(typeof f === "number" ? f : fixed[f]);
      return q && enclose(q);
    }
    if (typeof f === "string")
      return (at) => {
        const q = binary64(at[f]);
        return q && enclose(q);
      };
    if (!Array.isArray(f)) return;
    const a = compile(f[1]);
    if (!a) return;
    if (f.length === 2 && (f[0] === "Sin" || f[0] === "Cos")) {
      const cos = f[0] === "Cos";
      if (typeof a !== "function") return wave(a, cos);
      return (at) => {
        const b = a(at);
        return b && wave(b, cos);
      };
    }
    if (f.length !== 3) return;
    const op =
      f[0] === "Add"
        ? add
        : f[0] === "Subtract"
          ? (a: Box, b: Box) => add(a, neg(b))
          : f[0] === "Multiply"
            ? mul
            : undefined;
    const b = compile(f[2]);
    if (!op || !b) return;
    if (typeof a !== "function" && typeof b !== "function") return op(a, b);
    return (at) => {
      const l = typeof a === "function" ? a(at) : a,
        r = typeof b === "function" ? b(at) : b;
      return l && r && op(l, r);
    };
  }
  const node = compile(tree);
  return (at: At) => (typeof node === "function" ? node(at) : node);
}
const open: Verdict = {
  status: "unchecked",
  reason: "The requested evaluation error needs a tighter real enclosure.",
  open: ["evaluation_error_bound"],
};
function compareEvaluation(
  real: Box | undefined,
  at: Record<string, number>,
  raw: unknown,
  reported: unknown,
): Verdict {
  const actual = literal(raw),
    displayed = literal(reported);
  if (!real || !actual || !displayed) return open;
  const [lo, hi] = real;
  const minAbs = lo > 0n ? lo : hi < 0n ? -hi : 0n,
    maxAbs = max(abs(lo), abs(hi));
  const lowerTolerance = unit / 10000000000n + minAbs / 100000000n;
  const upperTolerance = ceil(unit, 10000000000n) + ceil(maxAbs, 100000000n);
  const bounds = real.map((n) => format(rational(n, unit)));
  for (const submitted of [actual, displayed]) {
    const [a, b] = enclose(submitted);
    if (a - hi > upperTolerance || lo - b > upperTolerance)
      return {
        status: "refuted",
        reason:
          "The returned value lies outside the allowed error at the exact input point.",
        point: Object.fromEntries(
          Object.entries(at).map(([v, n]) => {
            const [a, b] = binary64(n)!;
            return [v, { numerator: String(a), denominator: String(b) }];
          }),
        ),
        artifact: {
          bounds,
          submitted: format(submitted),
          accuracy: evaluationAccuracy,
        },
      };
    if (max(abs(a - hi), abs(b - lo)) > lowerTolerance) return open;
  }
  return {
    status: "proven",
    reason:
      "Directed arithmetic encloses the exact value at the binary64 inputs. Range reduction and alternating Taylor bounds enclose each trigonometric node. Both the archived value and its reported numeric projection satisfy the requested error bound.",
    artifact: {
      bounds,
      accuracy: evaluationAccuracy,
      workingPrecisionBits: 160,
      submitted: format(actual),
      projected: format(displayed),
    },
  };
}

export function checkEvaluation(
  tree: unknown,
  at: Record<string, number>,
  raw: unknown,
  reported: unknown,
) {
  return compareEvaluation(prepareEvaluation(tree, at)({}), at, raw, reported);
}
export function checkCompiledValues(
  tree: unknown,
  fixed: Record<string, number>,
  xs: number[],
  values: unknown[],
): Verdict {
  if (xs.length !== values.length || !xs.length || Object.hasOwn(fixed, "x"))
    return open;
  const evaluate = prepareEvaluation(tree, fixed);
  for (const [i, x] of xs.entries()) {
    const at = { ...fixed, x },
      v = compareEvaluation(evaluate(at), at, values[i], values[i]);
    if (v.status !== "proven")
      return { ...v, artifact: { index: i + 1, detail: v.artifact } };
  }
  return {
    status: "proven",
    reason:
      "Directed arithmetic bounds the error of every returned value at its scheduled binary64 input.",
    artifact: {
      checkedCalls: xs.length,
      accuracy: evaluationAccuracy,
      workingPrecisionBits: 160,
    },
  };
}

// For a positive argument reduced to at most 1/2, consecutive exponential
// terms have ratio at most 1/2. Twice the first omitted term bounds the tail.
export function expPiRootDifference(
  n: number,
  offset: bigint,
): readonly [Rational, Rational] | undefined {
  if (!Number.isSafeInteger(n) || n <= 0 || n > 256) return;
  const root = nthRoot(BigInt(n) * unit * unit, 2);
  let arg = mul(rescale(halfPi, 2n), [root, root + 1n]),
    steps = 0;
  while (arg[1] > unit / 2n) {
    arg = divide(arg, 2n);
    steps++;
  }
  let term: Box = [unit, unit],
    sum: Box = term;
  for (let j = 1; ; j++) {
    term = divide(mul(term, arg), BigInt(j));
    if (term[1] <= 2n) {
      sum = add(sum, [0n, 2n * term[1]]);
      break;
    }
    sum = add(sum, term);
  }
  for (let j = 0; j < steps; j++) sum = mul(sum, sum);
  return [
    rational(sum[0] - offset * unit, unit),
    rational(sum[1] - offset * unit, unit),
  ];
}
