// Exact rational functions of one variable over Q, and the proposer-side
// tools shared by the transform methods: squarefree decomposition, numerical
// location of linear and quadratic factors confirmed by exact division, and an
// exact linear solver. Nothing here is trusted by a checker without an exact
// comparison.
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import type { SparsePolynomial } from "./sparse.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  add,
  gcdPoly,
  multiply,
  one,
  plus,
  quotientRemainder,
  rational,
  times,
  zero,
  type Polynomial,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

export const maximumDegree = 12;

export const node = (
  v: unknown,
  h: string,
  n?: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && (n === undefined || v.length === n + 1);

export const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);

export const negative = ([a, b]: Rational): Rational => [-a, b];

export const inverse = ([a, b]: Rational): Rational => rational(b, a);

export const isZero = (p: Polynomial) => p.length === 1 && !p[0][0];

export const degree = (p: Polynomial) => (isZero(p) ? -1 : p.length - 1);

export const scalePoly = (p: Polynomial, c: Rational) =>
  isZero(p) ? p : p.map((x) => times(x, c));

export const power = (p: Polynomial, n: number) => {
  let r: Polynomial = [one];
  for (let i = 0; i < n; i++) r = multiply(r, p);
  return r;
};

export function binomial(n: number, k: number) {
  let r = 1n;
  for (let i = 1; i <= k; i++) r = (r * BigInt(n - k + i)) / BigInt(i);
  return r;
}

export function factorial(n: number) {
  let r = 1n;
  for (let i = 2; i <= n; i++) r *= BigInt(i);
  return r;
}

export function monic(p: Polynomial) {
  return scalePoly(p, inverse(p.at(-1)!));
}

export function dense(p: SparsePolynomial): Polynomial {
  const out: Rational[] = [zero];
  for (const [[e], c] of p.terms) {
    while (out.length <= e) out.push(zero);
    out[e] = c;
  }
  while (out.length > 1 && !out.at(-1)![0]) out.pop();
  return out;
}

export type Fraction = { n: Polynomial; d: Polynomial };

export function reduce({ n, d }: Fraction): Fraction {
  if (isZero(n)) return { n: [zero], d: [one] };
  const g = gcdPoly(n, d);
  if (degree(g) > 0) {
    n = quotientRemainder(n, g).quotient;
    d = quotientRemainder(d, g).quotient;
  }
  const lead = inverse(d.at(-1)!);
  return { n: scalePoly(n, lead), d: scalePoly(d, lead) };
}

export function sum(a: Fraction, b: Fraction): Fraction {
  return reduce({
    n: add(multiply(a.n, b.d), multiply(b.n, a.d)),
    d: multiply(a.d, b.d),
  });
}

export function sameFraction(a: Fraction, b: Fraction) {
  return isZero(add(multiply(a.n, b.d), scalePoly(multiply(b.n, a.d), [-1n, 1n])));
}
/** A rational function of one variable, or undefined. */

export function fractionOf(f: Formula, s: string): Fraction | undefined {
  const S = new SparseRing([s], "lex");
  function walk(v: Formula, depth: number): Fraction | undefined {
    if (depth > 64) return;
    if (typeof v === "number" || v === s || node(v, "Rational", 2)) {
      const p = expand(S, v);
      return p && { n: dense(p), d: [one] };
    }
    if (!Array.isArray(v)) return;
    const [h, ...args] = v as unknown as readonly [string, ...Formula[]];
    const parts = () => args.map((a) => walk(a, depth + 1));
    if (h === "Add") {
      const xs = parts();
      return xs.every(Boolean)
        ? xs.reduce((a, b) => sum(a!, b!))
        : undefined;
    }
    if (h === "Subtract" && args.length === 2) {
      const [a, b] = parts();
      return a && b ? sum(a, { n: scalePoly(b.n, [-1n, 1n]), d: b.d }) : undefined;
    }
    if (h === "Negate" && args.length === 1) {
      const [a] = parts();
      return a && { n: scalePoly(a.n, [-1n, 1n]), d: a.d };
    }
    if (h === "Multiply") {
      const xs = parts();
      if (!xs.every(Boolean)) return;
      return xs.reduce((a, b) =>
        reduce({ n: multiply(a!.n, b!.n), d: multiply(a!.d, b!.d) }),
      );
    }
    if (h === "Divide" && args.length === 2) {
      const [a, b] = parts();
      if (!a || !b || isZero(b.n)) return;
      return reduce({ n: multiply(a.n, b.d), d: multiply(a.d, b.n) });
    }
    if (h === "Power" && args.length === 2) {
      const k = args[1];
      if (typeof k !== "number" || !Number.isInteger(k) || Math.abs(k) > 24)
        return;
      const [a] = [walk(args[0], depth + 1)];
      if (!a || (k < 0 && isZero(a.n))) return;
      const n = power(a.n, Math.abs(k)),
        d = power(a.d, Math.abs(k));
      return reduce(k >= 0 ? { n, d } : { n: d, d: n });
    }
  }
  try {
    return walk(f, 0);
  } catch (error) {
    if (error instanceof RangeError) return;
    throw error;
  }
}

export type Factor =
  | { kind: "linear"; a: Rational; m: number }
  | { kind: "quadratic"; alpha: Rational; delta: Rational; m: number };

export function squarefree(p: Polynomial) {
  // Yun's algorithm over Q: p = ∏ q_i^i.
  const derivative = (f: Polynomial) =>
    f.length < 2
      ? ([zero] as Polynomial)
      : f.slice(1).map((c, i) => times(c, [BigInt(i + 1), 1n]));
  const out: { q: Polynomial; m: number }[] = [];
  let a = gcdPoly(p, derivative(p));
  let b = quotientRemainder(p, a).quotient;
  let c = quotientRemainder(derivative(p), a).quotient;
  let d = add(c, scalePoly(derivative(b), [-1n, 1n]));
  for (let i = 1; degree(b) > 0 && i <= maximumDegree; i++) {
    a = gcdPoly(b, d);
    if (degree(a) > 0) out.push({ q: monic(a), m: i });
    b = quotientRemainder(b, a).quotient;
    c = quotientRemainder(d, a).quotient;
    d = add(c, scalePoly(derivative(b), [-1n, 1n]));
  }
  return out;
}

export function approximate(x: number): Rational | undefined {
  // Continued fraction with bounded denominators.
  if (!Number.isFinite(x)) return;
  let h0 = 1n,
    h1 = 0n,
    k0 = 0n,
    k1 = 1n,
    v = x;
  for (let i = 0; i < 40; i++) {
    const a = Math.floor(v);
    if (Math.abs(a) > 1e12) return;
    const A = BigInt(a);
    [h0, h1] = [A * h0 + h1, h0];
    [k0, k1] = [A * k0 + k1, k0];
    if (k0 > 1_000_000n) return;
    if (Math.abs(Number(h0) / Number(k0) - x) < 1e-9 * Math.max(1, Math.abs(x)))
      return rational(h0, k0);
    const f = v - a;
    if (f < 1e-15) return rational(h0, k0);
    v = 1 / f;
  }
}

export function numericRoots(p: Polynomial): [number, number][] {
  // Durand–Kerner on the monic double-precision polynomial.
  const c = monic(p).map(([n, d]) => Number(n) / Number(d));
  const n = c.length - 1;
  let z: [number, number][] = Array.from({ length: n }, (_, k) => {
    const r = 0.4 + 0.9 * k,
      t = 0.7 + (2 * Math.PI * k) / n;
    return [r * Math.cos(t), r * Math.sin(t)];
  });
  const mul = (a: [number, number], b: [number, number]): [number, number] => [
    a[0] * b[0] - a[1] * b[1],
    a[0] * b[1] + a[1] * b[0],
  ];
  const div = (a: [number, number], b: [number, number]): [number, number] => {
    const m = b[0] * b[0] + b[1] * b[1];
    return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m];
  };
  for (let it = 0; it < 500; it++) {
    let moved = 0;
    z = z.map((zi, i) => {
      let v: [number, number] = [1, 0];
      for (let k = n - 1; k >= 0; k--) v = [mul(v, zi)[0] + c[k], mul(v, zi)[1]];
      let q: [number, number] = [1, 0];
      z.forEach((zj, j) => {
        if (j !== i) q = mul(q, [zi[0] - zj[0], zi[1] - zj[1]]);
      });
      const step = div(v, q);
      moved = Math.max(moved, Math.hypot(step[0], step[1]));
      return [zi[0] - step[0], zi[1] - step[1]];
    });
    if (moved < 1e-14) break;
  }
  return z;
}

export function divides(d: Polynomial, p: Polynomial) {
  const { quotient, remainder } = quotientRemainder(p, d);
  return isZero(remainder) ? quotient : undefined;
}
/** Split a squarefree monic polynomial into rational linear and quadratic factors. */

export function splitSquarefree(q: Polynomial) {
  const found: Polynomial[] = [];
  let rest = q;
  const roots = numericRoots(q);
  const used = new Set<number>();
  const tryFactor = (f: Polynomial | undefined, ids: number[]) => {
    if (!f || ids.some((i) => used.has(i))) return;
    const quotient = divides(f, rest);
    if (!quotient) return;
    found.push(f);
    rest = quotient;
    ids.forEach((i) => used.add(i));
  };
  roots.forEach(([x, y], i) => {
    if (Math.abs(y) > 1e-7 * Math.max(1, Math.abs(x))) return;
    const r = approximate(x);
    if (r) tryFactor([negative(r), one], [i]);
  });
  for (let i = 0; i < roots.length; i++)
    for (let j = i + 1; j < roots.length; j++) {
      if (used.has(i) || used.has(j)) continue;
      const [a, b] = roots[i],
        [c, d] = roots[j];
      const sumRe = a + c,
        sumIm = b + d,
        prodRe = a * c - b * d,
        prodIm = a * d + b * c;
      if (Math.abs(sumIm) > 1e-7 || Math.abs(prodIm) > 1e-7) continue;
      const p = approximate(-sumRe),
        r = approximate(prodRe);
      if (p && r) tryFactor([r, p, one], [i, j]);
    }
  return degree(rest) === 0 ? found : undefined;
}

export function factorDenominator(d: Polynomial): Factor[] | undefined {
  const factors: Factor[] = [];
  for (const { q, m } of squarefree(monic(d))) {
    const parts = splitSquarefree(q);
    if (!parts) return;
    for (const f of parts) {
      if (f.length === 2) factors.push({ kind: "linear", a: negative(f[0]), m });
      else {
        // s² + p s + r = (s − α)² + δ with α = −p/2, δ = r − p²/4.
        const alpha = times(f[1], [-1n, 2n]);
        const delta = plus(f[0], negative(times(alpha, alpha)));
        if (!delta[0]) return;
        factors.push({ kind: "quadratic", alpha, delta, m });
      }
    }
  }
  return factors;
}

// Transforms of the modes, as exact rational functions of s.
//   L{t^j e^(at)}                 = j!/(s−a)^(j+1)
//   L{t^j e^(αt) C(ωt)}           = j! E_{j+1}(z)/(z²+δ)^(j+1)
//   L{t^j e^(αt) S(ωt)/ω}         = j! O_{j+1}(z)/(z²+δ)^(j+1)
// with z = s−α, ω² = |δ|, C,S = cos,sin when δ>0 and cosh,sinh when δ<0,
// E_n = Σ_{m even} C(n,m) z^(n−m) (−δ)^(m/2), O_n = Σ_{m odd} C(n,m) z^(n−m) (−δ)^((m−1)/2).

export function rationalPower(c: Rational, k: number): Rational {
  let r: Rational = one;
  for (let i = 0; i < k; i++) r = times(r, c);
  return r;
}

export function solve(matrix: Rational[][], rhs: Rational[]): Rational[] | undefined {
  const n = rhs.length;
  const a = matrix.map((row, i) => [...row, rhs[i]]);
  for (let col = 0; col < n; col++) {
    const pivot = a.findIndex((row, i) => i >= col && row[col][0] !== 0n);
    if (pivot < 0) return;
    [a[col], a[pivot]] = [a[pivot], a[col]];
    const inv = inverse(a[col][col]);
    a[col] = a[col].map((x) => times(x, inv));
    for (let i = 0; i < n; i++) {
      if (i === col || !a[i][col][0]) continue;
      const f = a[i][col];
      a[i] = a[i].map((x, k) => plus(x, negative(times(f, a[col][k]))));
    }
  }
  return a.map((row) => row[n]);
}

/** √e = c·√m with m a squarefree positive integer (trial division bound 10^4). */
export function simplifiedSqrt(e: Rational): { c: Rational; m: bigint } {
  let m = e[0] * e[1],
    c = 1n;
  for (let p = 2n; p * p <= m && p < 10000n; p++)
    while (m % (p * p) === 0n) {
      m /= p * p;
      c *= p;
    }
  // √(n/d) = √(n·d)/d.
  return { c: rational(c, e[1]), m };
}
/** c/√e for an irrational √e, written (c/(s·m))·√m where √e = s·√m. */
export function overSqrt(c: Rational, e: Rational): Formula | undefined {
  const { c: s, m } = simplifiedSqrt(e);
  const k = literal(times(c, inverse(times(s, [m, 1n])))),
    root = Number(m);
  if (k === undefined || !Number.isSafeInteger(root)) return;
  return product([k, ["Sqrt", root]]);
}
/** √e for e > 0, as a rational when possible, otherwise c·√m with m squarefree. */
export function sqrtOf(e: Rational): { rational?: Rational; formula: Formula } | undefined {
  if (e[0] <= 0n) return;
  const r = rationalSquareRoot(e);
  if (r) return { rational: r, formula: literal(r)! };
  const { c, m } = simplifiedSqrt(e);
  const k = literal(c),
    root = Number(m);
  if (k === undefined || !Number.isSafeInteger(root)) return;
  return { formula: product([k, ["Sqrt", root]]) };
}

export const product = (factors: Formula[]): Formula => {
  // Flatten nested products so that each factor stays a direct argument.
  const fs = factors
    .flatMap((f) => (node(f, "Multiply") ? (f.slice(1) as Formula[]) : [f]))
    .filter((f) => f !== 1);
  return fs.length === 0 ? 1 : fs.length === 1 ? fs[0] : ["Multiply", ...fs];
};

export function constantOf(v: Formula): Rational | undefined {
  if (typeof v === "number")
    return Number.isSafeInteger(v) ? [BigInt(v), 1n] : undefined;
  if (node(v, "Negate", 1)) {
    const a = constantOf(v[1]);
    return a && negative(a);
  }
  if (node(v, "Divide", 2) || node(v, "Rational", 2)) {
    const a = constantOf(v[1]),
      b = constantOf(v[2]);
    return a && b && b[0] ? times(a, inverse(b)) : undefined;
  }
}

export function factorsOf(v: Formula): Formula[] {
  return node(v, "Multiply") ? v.slice(1).flatMap((f) => factorsOf(f as Formula)) : [v];
}

export function terms(body: Formula): Formula[] | undefined {
  if (node(body, "Add")) {
    const out: Formula[] = [];
    for (const b of body.slice(1)) {
      const x = terms(b as Formula);
      if (!x) return;
      out.push(...x);
    }
    return out;
  }
  if (node(body, "Subtract", 2)) {
    const [a, b] = [terms(body[1]), terms(body[2])];
    return a && b ? [...a, ...b.map((x): Formula => ["Negate", x])] : undefined;
  }
  return [body];
}

export function polynomialFormula(p: Polynomial, z: string): Formula | undefined {
  const parts: Formula[] = [];
  for (let e = p.length - 1; e >= 0; e--) {
    if (!p[e][0]) continue;
    const c = literal(p[e]);
    if (c === undefined) return;
    parts.push(product([c, e === 0 ? 1 : e === 1 ? z : ["Power", z, e]]));
  }
  return parts.length === 0 ? 0 : parts.length === 1 ? parts[0] : ["Add", ...parts];
}

export function fractionFormula({ n, d }: Fraction, z: string): Formula | undefined {
  const a = polynomialFormula(n, z),
    b = polynomialFormula(d, z);
  if (a === undefined || b === undefined) return;
  return degree(d) === 0 && d[0][0] === d[0][1] ? a : ["Divide", a, b];
}
