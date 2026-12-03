// Finite real integrals evaluated by reflecting the integration interval.
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { type Formula, literal } from "./logarithmic.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  type Rational,
  rational,
  plus,
  times,
  format,
  one,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const eq = (a: unknown, b: unknown) => JSON.stringify(a) === JSON.stringify(b);
const neg = (a: Rational): Rational => [-a[0], a[1]];
const div = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const same = (a: Rational, b: Rational) => a[0] === b[0] && a[1] === b[1];
const is = <H extends string>(
  f: unknown,
  h: H,
  n: number,
): f is readonly [H, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function lit(a: Rational): Formula {
  const f = literal(a);
  if (f === undefined)
    throw RangeError("Finite integral exceeds the literal budget");
  return f;
}
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const scale = (a: Rational, f: Formula) => mul(lit(a), f);
const lengthPi = (a: Rational) => scale(a, "Pi");
function log(r: Rational): Formula {
  if (same(r, one)) return 0;
  return r[0] < r[1] ? ["Negate", ["Ln", lit(div(one, r))]] : ["Ln", lit(r)];
}
function atan(r: Rational): Formula {
  return same(r, one) ? lengthPi(rational(1n, 4n)) : ["Arctan", lit(r)];
}
const oneVariable = new SparseRing(["IntegrationAtom"], "lex");
function polynomial(f: Formula, atom: Formula, maxDegree: number) {
  function replace(v: Formula): Formula {
    if (eq(v, atom)) return "IntegrationAtom";
    if (typeof v !== "object")
      return v === "IntegrationAtom" ? "UndeclaredAtom" : v;
    if (is(v, "Rational", 2)) return ["Divide", replace(v[1]), replace(v[2])];
    return [v[0], ...v.slice(1).map(replace)];
  }
  const p = expand(oneVariable, replace(f));
  if (!p || p.terms.some(([e]) => e[0] > maxDegree)) return;
  const values = Array<Rational>(maxDegree + 1).fill(zero);
  for (const [[d], k] of p.terms) values[d] = k;
  return values;
}
function constant(f: Formula) {
  return polynomial(f, "UnusedConstantSlot", 0)?.[0];
}
function frequency(f: Formula, x: string) {
  const p = polynomial(f, x, 1);
  return p && !p[0][0] && p[1][0] > 0n ? p[1] : undefined;
}
function factors(f: Formula): Formula[] {
  return is(f, "Multiply", 2) ? [...factors(f[1]), ...factors(f[2])] : [f];
}
function rationalTimesWave(f: Formula, head: string, x: string) {
  const list = factors(f),
    at = list.findIndex((e) => is(e, head, 1));
  if (at < 0) return;
  const wave = list.splice(at, 1)[0];
  if (!is(wave, head, 1)) return;
  const k = frequency(wave[1], x);
  if (!k) return;
  return { phase: wave[1], k, weight: list.reduce(mul, 1) };
}

type Evaluation = {
  value: Formula;
  pairedValue: Formula;
  multiplier: Rational;
  method: string;
  argument: string;
  lower: string;
  upper: string;
  details: unknown;
};
// atan(sqrt(q)) on its positive real branch.
function radicalAngle(q: Rational): { value: Formula; piMultiple?: Rational } {
  const piMultiple = same(q, rational(1n, 3n))
    ? rational(1n, 6n)
    : same(q, one)
      ? rational(1n, 4n)
      : same(q, rational(3n))
        ? rational(1n, 3n)
        : undefined;
  if (piMultiple) return { value: lengthPi(piMultiple), piMultiple };
  const s = rationalSquareRoot(q);
  return { value: s ? atan(s) : ["Arctan", ["Sqrt", lit(q)]] };
}

// Symmetrize the second integration variable over the same square [0,L]².
function arctangentSquare(
  f: Formula,
  x: string,
  L: Formula,
): Evaluation | undefined {
  if (!is(f, "Divide", 2) || !is(f[1], "Arctan", 1) || !is(f[2], "Multiply", 2))
    return;
  const end = constant(L);
  if (!end || end[0] <= 0n) return;
  const [p, root] = is(f[2][1], "Sqrt", 1)
    ? [f[2][2], f[2][1]]
    : [f[2][1], f[2][2]];
  if (!is(root, "Sqrt", 1)) return;
  const d = polynomial(p, x, 2),
    rad = polynomial(root[1], x, 2);
  if (
    !d ||
    !rad ||
    d[0][0] <= 0n ||
    d[1][0] ||
    rad[1][0] ||
    !same(d[2], one) ||
    !same(rad[2], one) ||
    !same(rad[0], plus(d[0], d[0]))
  )
    return;
  const angle = f[1][1];
  const isEnd = (v: Formula) => {
    const q = constant(v);
    return !!q && same(q, end);
  };
  const matchesRoot = (v: Formula) =>
    is(v, "Sqrt", 1) &&
    eq(polynomial(v[1], x, 2)?.map(format), rad.map(format));
  const reciprocal =
    is(angle, "Divide", 2) && isEnd(angle[1]) && matchesRoot(angle[2]);
  if (
    !reciprocal &&
    !(is(angle, "Divide", 2) && matchesRoot(angle[1]) && isEnd(angle[2])) &&
    !(same(end, one) && matchesRoot(angle))
  )
    return;
  const end2 = times(end, end),
    c = d[0];
  const mass = radicalAngle(div(end2, c));
  const upper = radicalAngle(div(end2, plus(rad[0], end2)));
  const massSquared: Formula = ["Power", mass.value, 2];
  const pairedValue: Formula = reciprocal
    ? massSquared
    : ["Subtract", mul("Pi", upper.value), massSquared];
  const multiplier = plus(c, c);
  let value = scale(div(one, multiplier), pairedValue);
  if (mass.piMultiple && (reciprocal || upper.piMultiple)) {
    const sq = times(mass.piMultiple, mass.piMultiple);
    const k = reciprocal ? sq : plus(upper.piMultiple!, neg(sq));
    value = scale(div(k, multiplier), ["Power", "Pi", 2]);
  }
  return {
    value,
    pairedValue,
    multiplier,
    method: "arctangent integral on a symmetric square",
    argument:
      "Integrate 1/(2c+x²+y²) in y from 0 to L to obtain atan(L/sqrt(2c+x²))/sqrt(2c+x²). Adding the integrand with x and y exchanged separates the two Cauchy factors. For the complementary angle use atan(z)+atan(1/z)=pi/2 and d atan(x/sqrt(2c+x²))/dx=c/((c+x²)sqrt(2c+x²)).",
    lower: "The positive constant c bounds both denominators away from zero.",
    upper:
      "Both kernels are continuous up to all four edges of the finite square, so interchanging variables preserves the integral.",
    details: {
      side: format(end),
      constant: format(c),
      reciprocal,
      swappedKernelSum: "1/((c+x²)(c+y²))",
      cauchyAngle: mass.value,
      endpointAngle: upper.value,
    },
  };
}

function serret(f: Formula, x: string, L: Formula): Evaluation | undefined {
  if (!is(f, "Divide", 2) || !is(f[1], "Ln", 1)) return;
  const end = constant(L),
    a = polynomial(f[1][1], x, 1),
    d = polynomial(f[2], x, 2);
  if (
    !end ||
    end[0] <= 0n ||
    !a ||
    a[0][0] <= 0n ||
    !d ||
    d[0][0] <= 0n ||
    d[1][0] ||
    d[2][0] <= 0n
  )
    return;
  const k2 = div(d[2], d[0]),
    k = rationalSquareRoot(k2);
  if (!k || !same(a[1], times(times(a[0], k2), end))) return;
  // T(x)=(L-x)/(1+k²Lx) preserves dx/(1+k²x²) with reversed orientation.
  const product = times(a[0], plus(a[0], times(a[1], end)));
  const mass = scale(div(one, times(d[0], k)), atan(times(k, end)));
  const pairedValue = mul(mass, log(product));
  return {
    value: scale(rational(1n, 2n), pairedValue),
    pairedValue,
    multiplier: rational(2n),
    method: "logarithm paired under a fractional-linear reflection",
    argument:
      "The reflection preserves the Cauchy weight and interchanges the endpoints. The product of the reflected logarithm arguments is the positive constant A(A+B L); integrating their sum gives the logarithm of this constant times the mass.",
    lower:
      "The logarithm argument and the quadratic denominator are strictly positive on the closed interval.",
    upper: "The smooth integrand has a finite value at the upper endpoint.",
    details: {
      weightScale: format(d[0]),
      frequency: format(k),
      end: format(end),
      reflectedProduct: format(product),
    },
  };
}
function sineRational(
  f: Formula,
  x: string,
  L: Formula,
): Evaluation | undefined {
  if (!is(f, "Divide", 2)) return;
  const wave = rationalTimesWave(f[1], "Sin", x);
  if (!wave) return;
  const { k, phase, weight } = wave,
    span = frequency(L, "Pi"),
    amp = polynomial(weight, x, 1),
    d = polynomial(f[2], ["Cos", phase], 2);
  if (
    !span ||
    !same(times(span, k), one) ||
    !amp ||
    !d ||
    d[0][0] <= 0n ||
    d[1][0] ||
    d[2][0] < 0n
  )
    return;
  const [A, , B] = d;
  let mass: Formula;
  if (!B[0]) mass = lit(div(rational(2n), times(k, A)));
  else {
    const ratio = div(B, A),
      s = rationalSquareRoot(ratio);
    const root: Formula = s ? lit(s) : ["Sqrt", lit(ratio)];
    const angle: Formula = s ? atan(s) : ["Arctan", root];
    mass = scale(div(rational(2n), times(k, B)), mul(root, angle));
  }
  const pairedAmplitude = add(
    lit(times(rational(2n), amp[0])),
    scale(amp[1], L),
  );
  const pairedValue = mul(pairedAmplitude, mass);
  return {
    value: scale(rational(1n, 2n), pairedValue),
    pairedValue,
    multiplier: rational(2n),
    method:
      "affine amplitude under reflection, followed by cosine substitution",
    argument:
      "Reflection around the midpoint fixes the sine and squared cosine. The affine amplitude plus its reflection is constant. Substituting u=cos(kx) in the remaining mass integrates 1/(A+B u²) from -1 to 1, divided by k.",
    lower:
      "The trigonometric integrand is smooth and the denominator is at least A>0.",
    upper: "Reflection gives the same bound at the upper endpoint.",
    details: {
      rate: format(k),
      lowerDenominatorBound: format(A),
      cosineSquare: format(B),
      pairedAmplitude,
      transformedBounds: [-1, 1],
    },
  };
}
function logWave(f: Formula, x: string, L: Formula): Evaluation | undefined {
  if (!is(f, "Ln", 1)) return;
  const sin = rationalTimesWave(f[1], "Sin", x),
    wave = sin ?? rationalTimesWave(f[1], "Cos", x);
  if (!wave) return;
  const span = frequency(L, "Pi"),
    b = constant(wave.weight);
  if (!span || !b || b[0] <= 0n) return;
  const width = times(span, wave.k),
    half = same(width, rational(1n, 2n));
  if (!half && (!sin || !same(width, one))) return;
  const atZero =
    "A simple zero gives log(distance) plus a bounded term. The integral of its absolute value has a finite one-sided limit.";
  const regular =
    "The logarithm has a positive, smooth argument at this endpoint.";
  const mean = log(div(b, rational(2n)));
  return {
    value: mul(L, mean),
    pairedValue: mul(L, mean),
    multiplier: one,
    method: "reflection and double angle for the real log-sine integral",
    argument:
      "On [0,π/2] reflection equates the log-sine and log-cosine integrals. Adding gives log(sin(2u))−log(2); doubling the variable and reflecting the second half gives back one copy of the original integral. Thus its mean is −log(2). A positive scale adds log(b).",
    lower: sin ? atZero : regular,
    upper: !half || !sin ? atZero : regular,
    details: {
      rate: format(wave.k),
      amplitude: format(b),
      scaledSpanInPi: format(width),
      lowerImproper: !!sin,
      upperImproper: !half || !sin,
    },
  };
}

// An exact comparison over real named constants. Treating rigorously positive
// atoms as indeterminates proves polynomial identities without assuming any
// algebraic independence of logarithms, radicals or pi.
function compare(candidate: Formula, identity: Formula, multiplier: Rational) {
  const atoms = new Map<string, string>();
  function atom(key: string) {
    if (!atoms.has(key)) atoms.set(key, "Atom" + atoms.size);
    return atoms.get(key)!;
  }
  function encode(v: Formula): Formula | undefined {
    if (v === "Pi") return atom("Pi");
    if (typeof v === "number") return Number.isSafeInteger(v) ? v : undefined;
    if (typeof v !== "object") return;
    if (is(v, "Rational", 2)) return encode(["Divide", v[1], v[2]]);
    if (is(v, "Ln", 1) || is(v, "Sqrt", 1) || is(v, "Arctan", 1)) {
      const r = constant(v[1]);
      if (v[0] === "Arctan" && !r && is(v[1], "Sqrt", 1)) {
        const q = constant(v[1][1]);
        if (q && q[0] > 0n) {
          const special = radicalAngle(q);
          if (special.piMultiple) return scale(special.piMultiple, atom("Pi"));
          const s = rationalSquareRoot(q);
          return s
            ? encode(["Arctan", lit(s)])
            : atom("atan(sqrt(" + format(q) + "))");
        }
      }
      if (!r) return;
      if (v[0] === "Sqrt") {
        if (r[0] < 0n) return;
        const s = rationalSquareRoot(r);
        return s ? lit(s) : atom("sqrt(" + format(r) + ")");
      }
      if (v[0] === "Arctan") {
        if (r[0] === 0n) return 0;
        if (r[0] < 0n) return ["Negate", encode(["Arctan", lit(neg(r))])!];
        return same(r, one)
          ? scale(rational(1n, 4n), atom("Pi"))
          : atom("atan(" + format(r) + ")");
      }
      if (r[0] <= 0n) return;
      if (same(r, one)) return 0;
      if (r[0] < r[1])
        return ["Negate", atom("log(" + format(div(one, r)) + ")")];
      return atom("log(" + format(r) + ")");
    }
    if (
      !["Add", "Subtract", "Multiply", "Divide", "Negate", "Power"].includes(
        v[0],
      )
    )
      return;
    const args = v.slice(1).map(encode);
    if (args.some((a) => a === undefined)) return;
    return [v[0], ...(args as Formula[])];
  }
  const v = encode(candidate),
    rhs = encode(identity);
  if (v === undefined || rhs === undefined) return;
  const ring = new SparseRing(
      atoms.size ? [...atoms.values()] : ["Unit"],
      "lex",
    ),
    a = expand(ring, v),
    b = expand(ring, rhs);
  if (a && b) return a.scale(multiplier).sub(b);
}
export function definiteClassical(command: Formula) {
  if (!is(command, "Integrate", 2) || !is(command[2], "Tuple", 3)) return;
  const [, x, from, to] = command[2];
  if (typeof x !== "string" || x === "Pi") return;
  const reversed = to === 0 && from !== 0,
    L = reversed ? from : to;
  if (!reversed && from !== 0) return;
  let proof: Evaluation | undefined;
  try {
    proof =
      arctangentSquare(command[1], x, L) ??
      serret(command[1], x, L) ??
      sineRational(command[1], x, L) ??
      logWave(command[1], x, L);
  } catch (error) {
    if (error instanceof RangeError) return;
    throw error;
  }
  if (!proof) return;
  const derived = proof,
    value = reversed ? scale(neg(one), derived.value) : derived.value;
  function assess(candidate: Formula): Verdict {
    let residual;
    try {
      residual = compare(
        candidate,
        derived.pairedValue,
        reversed ? neg(derived.multiplier) : derived.multiplier,
      );
    } catch (error) {
      if (!(error instanceof RangeError)) throw error;
    }
    const artifact = {
      orientedBounds: [from, to],
      interior: "continuous on the open interval",
      lowerApproach: { point: 0, side: "right", argument: derived.lower },
      upperApproach: { point: L, side: "left", argument: derived.upper },
      absoluteConvergence: "proven",
      method: derived.method,
      argument: derived.argument,
      identity: derived.details,
    };
    if (residual && !residual.terms.length)
      return {
        status: "proven",
        reason:
          "The submitted value satisfies the exact integral identity with its oriented limits. The two endpoint limits are separately absolutely convergent.",
        artifact,
      };
    if (
      residual?.terms.length &&
      residual.terms.every(
        ([, k]) => k[0] > 0n === residual.terms[0][1][0] > 0n,
      )
    )
      return {
        status: "refuted",
        point: {},
        reason:
          "After the exact integral identity, every nonzero residual monomial has the same strict sign and each of its constant factors is positive.",
        artifact,
      };
    return {
      status: "unchecked",
      reason:
        "Equality of the submitted constant to the reflected-integral identity remains open.",
      open: ["exact_value_identity"],
      artifact,
    };
  }
  return { value, assess };
}
