import { gcd } from "../prototypes/integer-factorization/math.ts";
import { asRationalPolynomial } from "../prototypes/polynomial-factorization/check.ts";
import {
  add,
  evaluate,
  format,
  multiply,
  one,
  plus,
  rational,
  quotientRemainder,
  times,
  zero,
  type Polynomial,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

export type Formula = number | string | readonly [string, ...Formula[]];
const negative = (q: Rational): Rational => [-q[0], q[1]];
const reciprocal = ([n, d]: Rational) => rational(d, n);
const difference = (a: Rational, b: Rational) => plus(a, negative(b));
const same = (a: Rational, b: Rational) => difference(a, b)[0] === 0n;
const isZero = (p: Polynomial) => p.length === 1 && !p[0][0];
const node = (
  f: Formula,
  h: string,
  count: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === count + 1;

// Keep poles from the original expression. In particular x/x has a hole at zero.
function fraction(input: Formula): readonly [Formula, Formula] | undefined {
  if (node(input, "Divide", 2)) return [input[1], input[2]];
  if (node(input, "Power", 2) && input[2] === -1) return [1, input[1]];
  if (node(input, "Multiply", 2)) {
    for (const [a, b] of [
      [input[1], input[2]],
      [input[2], input[1]],
    ])
      if (node(b, "Power", 2) && b[2] === -1) return [a, b[1]];
  }
}
export function polynomial(f: Formula) {
  // The polynomial normalizer permits p^0. That can erase undefined 0^0.
  function admissible(v: Formula): boolean {
    if (typeof v !== "object") return typeof v === "number" || v === "x";
    if (!Array.isArray(v)) return false;
    if (v[0] === "Power" && !(typeof v[2] === "number" && v[2] > 0))
      return false;
    return v.slice(1).every(admissible);
  }
  return admissible(f) ? asRationalPolynomial(f) : undefined;
}
export function literal(q: Rational): Formula | undefined {
  const [n, d] = q.map(Number);
  if (Number.isSafeInteger(n) && Number.isSafeInteger(d))
    return d === 1 ? n : ["Divide", n, d];
}
function integerValue(n: bigint): Formula {
  if (Number.isSafeInteger(Number(n))) return Number(n);
  if (n < 0n) return ["Negate", integerValue(-n)];
  const radix = 1_000_000_000n;
  return [
    "Add",
    ["Multiply", integerValue(n / radix), Number(radix)],
    Number(n % radix),
  ];
}
export function numberValue(q: Rational): Formula {
  return literal(q) ?? ["Divide", integerValue(q[0]), integerValue(q[1])];
}

function at(p: Polynomial, x: Rational) {
  return p.reduceRight((v, c) => plus(times(v, x), c), zero);
}
// Synthetic division by x-r. The caller must check the remainder.
function divideLinear(p: Polynomial, r: Rational) {
  const q: Polynomial = [];
  for (let i = p.length - 1; i > 0; i--)
    q[i - 1] = plus(p[i], times(q[i] ?? zero, r));
  return { q, remainder: plus(p[0], times(q[0] ?? zero, r)) };
}
// Rational-root theorem after clearing the coefficient denominators. Bound the
// divisor search; a denominator is admitted only after all factors divide out.
function divisors(n: bigint) {
  if (n < 0n) n = -n;
  if (n > 1000000n) return [];
  const result: bigint[] = [];
  for (let i = 1n; i * i <= n; i++)
    if (n % i === 0n) {
      result.push(i);
      if (i * i !== n) result.push(n / i);
    }
  return result;
}
export function splitRationalRoots(d: Polynomial, source?: Formula) {
  const hints = new Map<string, Rational>();
  function hint(e: Formula) {
    if (node(e, "Multiply", 2)) {
      hint(e[1]);
      hint(e[2]);
    } else if (node(e, "Power", 2)) hint(e[1]);
    else {
      const a = polynomial(e);
      if (a?.length === 2) {
        const r = times(negative(a[0]), reciprocal(a[1]));
        hints.set(format(r), r);
      }
    }
  }
  if (source !== undefined) hint(source);
  let rest = d;
  const roots: Rational[] = [];
  function remove(r: Rational) {
    while (rest.length > 1 && !at(rest, r)[0]) {
      if (!roots.some((a) => same(a, r))) roots.push(r);
      rest = divideLinear(rest, r).q;
    }
  }
  remove(zero);
  for (const r of hints.values()) remove(r);
  if (rest.length > 2) {
    const lcm = rest.reduce((a, [, b]) => (a / gcd(a, b)) * b, 1n);
    const ints = rest.map(([n, d]) => n * (lcm / d));
    const content = ints.reduce(gcd, 0n);
    const ns = divisors(ints[0] / content),
      ds = divisors(ints.at(-1)! / content);
    outer: for (const d of ds)
      for (const n of ns) {
        remove(rational(n, d));
        remove(rational(-n, d));
        if (rest.length <= 2) break outer;
      }
  }
  if (rest.length === 2) remove(times(negative(rest[0]), reciprocal(rest[1])));
  roots.sort((a, b) => {
    const n = difference(a, b)[0];
    return n < 0n ? -1 : n > 0n ? 1 : 0;
  });
  return { roots, rest };
}

export function rationalDenominator(input: Formula) {
  const pair = fraction(input);
  if (!pair) return;
  const p = polynomial(pair[0]),
    d = polynomial(pair[1]);
  if (!p || !d || d.length < 2 || d.length > 17 || p.length > 33) return;
  const { roots, rest } = splitRationalRoots(d, pair[1]);
  if (roots.some((r) => literal(r) === undefined)) return;
  return { p, d, roots, rest };
}
export function logarithmicProblem(input: Formula) {
  const p = rationalDenominator(input);
  return p?.rest.length === 1 ? p : undefined;
}
export type RationalProblem = NonNullable<
  ReturnType<typeof rationalDenominator>
>;
export function proposeLogs(
  { p, d, roots }: RationalProblem,
  squaredLogs = false,
): Formula | undefined {
  const terms: Formula[] = [];
  // Long division gives the polynomial part. The proper fraction at a pole
  // r of order m is obtained from the first m Taylor coefficients of
  // (x-r)^m P/D at r. Only a nonzero residue contributes a logarithm.
  const { quotient, remainder } = quotientRemainder(p, d);
  for (let k = quotient.length - 1; k >= 0; k--) {
    const c = quotient[k];
    if (!c[0]) continue;
    const a = literal(times(c, rational(1n, BigInt(k + 1))));
    if (a === undefined) return;
    const power: Formula = k === 0 ? "x" : ["Power", "x", k + 1];
    terms.push(a === 1 ? power : ["Multiply", a, power]);
  }
  for (const r of roots) {
    let cofactor = d,
      m = 0;
    while (cofactor.length > 1 && !at(cofactor, r)[0]) {
      m++;
      cofactor = divideLinear(cofactor, r).q;
    }
    const taylor = (p: Polynomial) => {
      const series: Rational[] = [];
      for (let i = 0; i < m; i++) {
        const v = divideLinear(p, r);
        series.push(v.remainder);
        p = v.q.length ? v.q : [zero];
      }
      return series;
    };
    const b = taylor(cofactor),
      c = taylor(remainder);
    const a: Formula = r[0] ? ["Subtract", "x", literal(r)!] : "x";
    for (let i = 0; i < m; i++) {
      for (let j = 1; j <= i; j++)
        c[i] = difference(c[i], times(b[j], c[i - j]));
      c[i] = times(c[i], reciprocal(b[0]));
      if (!c[i][0]) continue;
      const k = m - i - 1;
      const factor = literal(
        k
          ? times(c[i], rational(-1n, BigInt(k)))
          : squaredLogs
            ? times(c[i], [1n, 2n])
            : c[i],
      );
      if (factor === undefined) return;
      if (k) terms.push(["Divide", factor, k === 1 ? a : ["Power", a, k]]);
      else {
        const log: Formula = ["Ln", squaredLogs ? ["Power", a, 2] : ["Abs", a]];
        terms.push(factor === 1 ? log : ["Multiply", factor, log]);
      }
    }
  }
  return terms.reduce<Formula>((a, b) => (a === 0 ? b : ["Add", a, b]), 0);
}

export function polePremises({ roots }: RationalProblem) {
  return roots.map((r, i) => ({
    id: "nonzero-" + (i + 1),
    expression: {
      latex: "x\\ne " + format(r),
      source: {
        syntax: "MathJSON",
        text: JSON.stringify(["NotEqual", "x", literal(r)]),
      },
    },
  }));
}

export function checkLogs(
  { p, d, roots }: RationalProblem,
  value: Formula,
): Verdict {
  const used = roots.map((_, i) => "nonzero-" + (i + 1));
  const intervals = Array.from({ length: roots.length + 1 }, (_, i) => ({
    lower: i ? format(roots[i - 1]) : "-infinity",
    upper: i < roots.length ? format(roots[i]) : "+infinity",
    open: true,
    constant: "C" + (i + 1),
  }));
  let derivativeNumerator: Polynomial = [zero];
  const guards: { argument: Formula; excludedZero: string }[] = [];
  let witness: Rational | undefined;
  function visit(f: Formula, scale: Rational): boolean {
    if (node(f, "Add", 2) || node(f, "Subtract", 2))
      return (
        visit(f[1], scale) &&
        visit(f[2], f[0] === "Add" ? scale : negative(scale))
      );
    if (node(f, "Negate", 1)) return visit(f[1], negative(scale));
    if (node(f, "Multiply", 2)) {
      for (const [a, b] of [
        [f[1], f[2]],
        [f[2], f[1]],
      ]) {
        const c = polynomial(a);
        if (c?.length === 1) return visit(b, times(scale, c[0]));
      }
    }
    if (node(f, "Divide", 2)) {
      const c = polynomial(f[2]);
      if (c?.length === 1 && c[0][0])
        return visit(f[1], times(scale, reciprocal(c[0])));
      const denom = f[2];
      if (node(denom, "Multiply", 2)) {
        for (const [a, b] of [
          [denom[1], denom[2]],
          [denom[2], denom[1]],
        ]) {
          const scalar = polynomial(a);
          if (scalar?.length === 1 && scalar[0][0])
            return visit(
              ["Divide", f[1], b],
              times(scale, reciprocal(scalar[0])),
            );
        }
      }
      const n = polynomial(f[1]);
      const power = node(denom, "Power", 2);
      const k = power ? denom[2] : 1,
        a = polynomial(power ? denom[1] : denom);
      if (
        n?.length === 1 &&
        a?.length === 2 &&
        typeof k === "number" &&
        Number.isSafeInteger(k) &&
        k >= 1 &&
        k < d.length
      ) {
        const root = times(negative(a[0]), reciprocal(a[1]));
        if (!roots.some((r) => same(r, root))) return false;
        let q = d;
        for (let i = 0; i <= k; i++) {
          if (q.length < 2) return false;
          const v = divideLinear(q, root);
          if (v.remainder[0]) return false;
          q = v.q;
        }
        let coefficient = times(times(scale, n[0]), [-BigInt(k), 1n]);
        for (let i = 0; i < k; i++)
          coefficient = times(coefficient, reciprocal(a[1]));
        derivativeNumerator = add(
          derivativeNumerator,
          multiply([coefficient], q),
        );
        return true;
      }
    }
    if (!node(f, "Ln", 1)) {
      const poly = polynomial(f);
      if (!poly) return false;
      const diff = poly
        .slice(1)
        .map((c, i) => times(times(c, [BigInt(i + 1), 1n]), scale));
      if (diff.length)
        derivativeNumerator = add(derivativeNumerator, multiply(d, diff));
      return true;
    }
    const argument = f[1];
    const abs = node(argument, "Abs", 1),
      squared = node(argument, "Power", 2) && argument[2] === 2,
      a = abs || squared ? argument[1] : argument;
    const linear = polynomial(a);
    if (linear?.length !== 2) return false;
    const root = times(negative(linear[0]), reciprocal(linear[1]));
    if (!abs && !squared) {
      // On the side opposite the slope the real logarithm is undefined.
      let x = root;
      do {
        x = plus(x, linear[1][0] > 0n ? [-1n, 1n] : one);
      } while (!at(d, x)[0]);
      witness = x;
      return false;
    }
    if (!roots.some((r) => same(root, r))) {
      witness = root;
      return false;
    }
    guards.push({ argument: f[1], excludedZero: format(root) });
    const { q, remainder } = divideLinear(d, root);
    if (remainder[0]) return false;
    derivativeNumerator = add(
      derivativeNumerator,
      multiply([squared ? times(scale, [2n, 1n]) : scale], q),
    );
    return true;
  }
  let accepted: boolean;
  try {
    accepted = visit(value, one);
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    return {
      status: "unchecked",
      reason:
        "Polynomial degree budget exceeded while clearing the candidate denominators",
      open: ["definedness_and_derivative"],
    };
  }
  const refute = (q: Rational, reason: string): Verdict => ({
    status: "refuted",
    used: [],
    reason,
    point: { x: { numerator: String(q[0]), denominator: String(q[1]) } },
    artifact: { inputDenominator: format(at(d, q)) },
  });
  if (witness)
    return refute(
      witness,
      "The input is defined and a real logarithm in the candidate has a nonpositive argument",
    );
  if (!accepted)
    return {
      status: "unchecked",
      reason: "Candidate outside the polynomial and affine-logarithm checker",
      open: ["definedness_and_derivative"],
    };
  const residual = add(derivativeNumerator, multiply([[-1n, 1n]], p));
  if (!isZero(residual)) {
    let i = 0n;
    while (!evaluate(d, i)[0] || !evaluate(residual, i)[0]) i++;
    return refute(
      [i, 1n],
      "The derivative differs from the input at this regular point",
    );
  }
  return {
    status: "proven",
    used,
    reason:
      "On each open component every logarithm has positive argument. Differentiation and clearing the nonzero denominator give the original numerator coefficient by coefficient.",
    artifact: {
      intervals,
      logarithmGuards: guards,
      denominator: d.map(format),
      derivativeNumerator: derivativeNumerator.map(format),
    },
  };
}
