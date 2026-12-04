// Inverse unilateral Laplace transform of a rational function whose
// denominator splits over Q into linear and quadratic factors. A polynomial
// part gives Dirac distributions δ^(k) at 0, written ["Dirac", k, 0] as in the
// provisional OpenSymbolicRules distributions profile.
//
// The proposer locates the factors numerically, confirms each one by exact
// division and solves an undetermined-coefficient system over Q. The checker
// does not trust any of it: it parses the submitted causal combination of
// t^j e^(at), cos, sin, cosh and sinh modes, transforms every mode exactly and
// compares the sum with the input as rational functions.
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  add,
  format,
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
import type { Verdict } from "./trace.ts";

const maximumDegree = 12;
const node = (
  v: unknown,
  h: string,
  n?: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && (n === undefined || v.length === n + 1);
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const negative = ([a, b]: Rational): Rational => [-a, b];
const inverse = ([a, b]: Rational): Rational => rational(b, a);
const isZero = (p: Polynomial) => p.length === 1 && !p[0][0];
const degree = (p: Polynomial) => (isZero(p) ? -1 : p.length - 1);
const scalePoly = (p: Polynomial, c: Rational) =>
  isZero(p) ? p : p.map((x) => times(x, c));
const power = (p: Polynomial, n: number) => {
  let r: Polynomial = [one];
  for (let i = 0; i < n; i++) r = multiply(r, p);
  return r;
};
function binomial(n: number, k: number) {
  let r = 1n;
  for (let i = 1; i <= k; i++) r = (r * BigInt(n - k + i)) / BigInt(i);
  return r;
}
function factorial(n: number) {
  let r = 1n;
  for (let i = 2; i <= n; i++) r *= BigInt(i);
  return r;
}
function monic(p: Polynomial) {
  return scalePoly(p, inverse(p.at(-1)!));
}
function dense(p: SparsePolynomial): Polynomial {
  const out: Rational[] = [zero];
  for (const [[e], c] of p.terms) {
    while (out.length <= e) out.push(zero);
    out[e] = c;
  }
  while (out.length > 1 && !out.at(-1)![0]) out.pop();
  return out;
}
const open = (id: string, reason?: string): Verdict => ({
  status: "unchecked",
  open: [id],
  reason:
    reason ??
    "The submitted inverse has an open support or forward-transform obligation.",
});

// --- Rational functions of s -------------------------------------------------

type Fraction = { n: Polynomial; d: Polynomial };
function reduce({ n, d }: Fraction): Fraction {
  if (isZero(n)) return { n: [zero], d: [one] };
  const g = gcdPoly(n, d);
  if (degree(g) > 0) {
    n = quotientRemainder(n, g).quotient;
    d = quotientRemainder(d, g).quotient;
  }
  const lead = inverse(d.at(-1)!);
  return { n: scalePoly(n, lead), d: scalePoly(d, lead) };
}
function sum(a: Fraction, b: Fraction): Fraction {
  return reduce({
    n: add(multiply(a.n, b.d), multiply(b.n, a.d)),
    d: multiply(a.d, b.d),
  });
}
function sameFraction(a: Fraction, b: Fraction) {
  return isZero(add(multiply(a.n, b.d), scalePoly(multiply(b.n, a.d), [-1n, 1n])));
}
/** A rational function of one variable, or undefined. */
function fractionOf(f: Formula, s: string): Fraction | undefined {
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

// --- Proposer: factor the denominator and solve for the coefficients --------

type Factor =
  | { kind: "linear"; a: Rational; m: number }
  | { kind: "quadratic"; alpha: Rational; delta: Rational; m: number };

function squarefree(p: Polynomial) {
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
function approximate(x: number): Rational | undefined {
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
function numericRoots(p: Polynomial): [number, number][] {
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
function divides(d: Polynomial, p: Polynomial) {
  const { quotient, remainder } = quotientRemainder(p, d);
  return isZero(remainder) ? quotient : undefined;
}
/** Split a squarefree monic polynomial into rational linear and quadratic factors. */
function splitSquarefree(q: Polynomial) {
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
function factorDenominator(d: Polynomial): Factor[] | undefined {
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
function shifted(alpha: Rational): Polynomial {
  return [negative(alpha), one];
}
function rationalPower(c: Rational, k: number): Rational {
  let r: Rational = one;
  for (let i = 0; i < k; i++) r = times(r, c);
  return r;
}
function exponentialMode(a: Rational, j: number): Fraction {
  return {
    n: [[factorial(j), 1n]],
    d: power(shifted(a), j + 1),
  };
}
function oscillatoryMode(
  alpha: Rational,
  delta: Rational,
  j: number,
  odd: boolean,
): Fraction {
  const z = shifted(alpha),
    n = j + 1;
  let num: Polynomial = [zero];
  for (let m = odd ? 1 : 0; m <= n; m += 2) {
    const c = times(
      [binomial(n, m), 1n],
      rationalPower(negative(delta), odd ? (m - 1) / 2 : m / 2),
    );
    num = add(num, scalePoly(power(z, n - m), c));
  }
  const quadratic = add(multiply(z, z), [delta]);
  return {
    n: scalePoly(num, [factorial(j), 1n]),
    d: power(quadratic, n),
  };
}

type Mode =
  | { kind: "exp"; a: Rational; j: number }
  | { kind: "osc"; alpha: Rational; delta: Rational; j: number; odd: boolean };
function modeTransform(m: Mode): Fraction {
  return m.kind === "exp"
    ? exponentialMode(m.a, m.j)
    : oscillatoryMode(m.alpha, m.delta, m.j, m.odd);
}

function solve(matrix: Rational[][], rhs: Rational[]): Rational[] | undefined {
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

function proposeModes(F: Fraction, factors: Factor[]) {
  const modes: Mode[] = [];
  for (const f of factors)
    for (let j = 0; j < f.m; j++) {
      if (f.kind === "linear") modes.push({ kind: "exp", a: f.a, j });
      else
        for (const odd of [false, true])
          modes.push({ kind: "osc", alpha: f.alpha, delta: f.delta, j, odd });
    }
  const D = F.d,
    size = degree(D);
  if (modes.length !== size) return;
  // Σ c_k N_k (D / D_k) = N, compared coefficient by coefficient.
  const columns = modes.map((m) => {
    const { n, d } = modeTransform(m);
    const cofactor = divides(d, D);
    if (!cofactor) return;
    const p = multiply(n, cofactor);
    return Array.from({ length: size }, (_, i) => p[i] ?? zero);
  });
  if (columns.some((c) => !c)) return;
  const matrix = Array.from({ length: size }, (_, i) =>
    columns.map((c) => c![i]),
  );
  const rhs = Array.from({ length: size }, (_, i) => F.n[i] ?? zero);
  const c = solve(matrix, rhs);
  return c && modes.map((m, i) => ({ mode: m, c: c[i] })).filter((x) => x.c[0]);
}

// --- Formulas ----------------------------------------------------------------

function sqrtOf(e: Rational): { rational?: Rational; formula: Formula } | undefined {
  const r = rationalSquareRoot(e);
  if (r) return { rational: r, formula: literal(r)! };
  const l = literal(e);
  return l === undefined ? undefined : { formula: ["Sqrt", l] };
}
const product = (factors: Formula[]): Formula => {
  const fs = factors.filter((f) => f !== 1);
  return fs.length === 0 ? 1 : fs.length === 1 ? fs[0] : ["Multiply", ...fs];
};
function modeFormula(
  { mode, c }: { mode: Mode; c: Rational },
  t: string,
): Formula | undefined {
  const tj: Formula = mode.j === 0 ? 1 : mode.j === 1 ? t : ["Power", t, mode.j];
  const a = mode.kind === "exp" ? mode.a : mode.alpha;
  const growth: Formula = a[0]
    ? ["Exp", product([literal(a)!, t])]
    : 1;
  if (literal(a) === undefined) return;
  if (mode.kind === "exp") {
    const k = literal(c);
    return k === undefined ? undefined : product([k, tj, growth]);
  }
  const trig = mode.delta[0] > 0n;
  const e = trig ? mode.delta : negative(mode.delta);
  const omega = sqrtOf(e);
  if (!omega) return;
  const head = mode.odd ? (trig ? "Sin" : "Sinh") : trig ? "Cos" : "Cosh";
  const wave: Formula = [head, product([omega.formula, t])];
  if (!mode.odd) {
    const k = literal(c);
    return k === undefined ? undefined : product([k, tj, growth, wave]);
  }
  // c · S(ωt)/ω: a rational ω divides c; otherwise c/ω = (c/e)·√e.
  if (omega.rational) {
    const k = literal(times(c, inverse(omega.rational)));
    return k === undefined ? undefined : product([k, tj, growth, wave]);
  }
  const k = literal(times(c, inverse(e)));
  return k === undefined
    ? undefined
    : product([k, omega.formula, tj, growth, wave]);
}

// --- Checker: transform a submitted causal combination back ------------------

function constantOf(v: Formula): Rational | undefined {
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
function linearRate(v: Formula, t: string): Rational | undefined {
  const T = new SparseRing([t], "lex");
  const p = expand(T, v);
  if (!p || p.terms.some(([[e]]) => e !== 1)) return;
  return p.terms[0]?.[1] ?? zero;
}
function factorsOf(v: Formula): Formula[] {
  return node(v, "Multiply") ? v.slice(1).flatMap((f) => factorsOf(f as Formula)) : [v];
}
type Parsed = {
  c: Rational;
  roots: Rational[]; // radicands of √ factors in the coefficient
  j: number;
  a: Rational;
  wave?: { head: string; square: Rational; rootOf?: Rational; scale: Rational };
};
function parseFrequency(arg: Formula, t: string) {
  // ω t with ω = q, q·√e or √e.
  const factors = factorsOf(arg);
  let q: Rational = one,
    root: Rational | undefined,
    seen = false;
  for (const f of factors) {
    if (f === t && !seen) seen = true;
    else if (node(f, "Sqrt", 1) && !root) {
      root = constantOf(f[1]);
      if (!root || root[0] <= 0n) return;
    } else {
      const k = constantOf(f);
      if (!k) return;
      q = times(q, k);
    }
  }
  if (!seen || !q[0]) return;
  const square = root ? times(times(q, q), root) : times(q, q);
  return { square, rootOf: root, scale: q };
}
function parseTerm(term: Formula, t: string): Parsed | undefined {
  const out: Parsed = { c: one, roots: [], j: 0, a: zero };
  const factors = factorsOf(term);
  for (const f of factors) {
    const k = constantOf(f);
    if (k) out.c = times(out.c, k);
    else if (f === t) out.j += 1;
    else if (node(f, "Power", 2) && f[1] === t && typeof f[2] === "number") {
      if (!Number.isInteger(f[2]) || f[2] < 1 || f[2] > 24) return;
      out.j += f[2];
    } else if (node(f, "Exp", 1)) {
      const a = linearRate(f[1], t);
      if (!a) return;
      out.a = plus(out.a, a);
    } else if (node(f, "Sqrt", 1)) {
      const e = constantOf(f[1]);
      if (!e || e[0] <= 0n) return;
      out.roots.push(e);
    } else if (
      Array.isArray(f) &&
      ["Cos", "Sin", "Cosh", "Sinh"].includes(f[0] as string) &&
      f.length === 2 &&
      !out.wave
    ) {
      const w = parseFrequency(f[1] as Formula, t);
      if (!w) return;
      out.wave = { head: f[0] as string, ...w };
    } else return;
  }
  return out;
}
function terms(body: Formula): Formula[] | undefined {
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
function termTransform(term: Formula, t: string): Fraction | undefined {
  let sign: Rational = one;
  while (node(term, "Negate", 1)) {
    sign = negative(sign);
    term = term[1];
  }
  const p = parseTerm(term, t);
  if (!p) return;
  if (p.j > 24) return;
  // Combine the radicands of the coefficient into one square root.
  let radicand: Rational = one;
  for (const r of p.roots) radicand = times(radicand, r);
  let c = times(sign, p.c);
  if (!p.wave) {
    if (p.roots.length) {
      const r = rationalSquareRoot(radicand);
      if (!r) return;
      c = times(c, r);
    }
    const f = exponentialMode(p.a, p.j);
    return { n: scalePoly(f.n, c), d: f.d };
  }
  const { head, square } = p.wave;
  const trig = head === "Cos" || head === "Sin";
  const delta = trig ? square : negative(square);
  const odd = head === "Sin" || head === "Sinh";
  // c·√radicand·S(ωt) = (c·√radicand·ω)·S(ωt)/ω, and ω = √square.
  const product = odd ? times(radicand, square) : radicand;
  const r = rationalSquareRoot(product);
  if (!r) return;
  // For an even mode the sign of ω is immaterial; for an odd mode it is the
  // sign of the scale q written in front of the radical.
  const s = odd && p.wave.scale[0] < 0n ? negative(r) : r;
  const f = oscillatoryMode(p.a, delta, p.j, odd);
  return { n: scalePoly(f.n, times(c, s)), d: f.d };
}
function branch(v: unknown, t: string): Formula | undefined {
  if (
    !node(v, "Which", 4) ||
    v[2] !== 0 ||
    v[3] !== "True" ||
    (!same(v[1], ["Less", t, 0]) && !same(v[1], ["LessEqual", t, 0]))
  )
    return;
  return v[4] as Formula;
}

export function rationalInverseLaplace(source: Record<string, unknown>) {
  if (
    !node(source.command, "InverseLaplaceTransform", 3) ||
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "convention"].includes(k),
    ) ||
    (source.convention !== undefined && source.convention !== "unilateral") ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  const [, input, s0, t0] = source.command as readonly [string, Formula, unknown, unknown];
  if (
    typeof s0 !== "string" ||
    typeof t0 !== "string" ||
    s0 === t0 ||
    ![s0, t0].every((v) => /^[a-z][a-z0-9]*$/.test(v))
  )
    return;
  const s: string = s0,
    t: string = t0;
  if (
    source.domains !== undefined &&
    (!source.domains ||
      typeof source.domains !== "object" ||
      Array.isArray(source.domains) ||
      Object.entries(source.domains).some(
        ([v, d]) => !((v === s && d === "complex") || (v === t && d === "real")),
      ))
  )
    return;
  const fraction = fractionOf(translate(input), s);
  if (
    !fraction ||
    isZero(fraction.n) ||
    degree(fraction.d) > maximumDegree ||
    degree(fraction.n) > maximumDegree + degree(fraction.d)
  )
    return;
  const F: Fraction = fraction;
  // F = q + r/D. The polynomial part q gives Σ q_k δ^(k)_0.
  const { quotient, remainder } =
    degree(F.d) === 0
      ? { quotient: scalePoly(F.n, inverse(F.d[0])), remainder: [zero] as Polynomial }
      : quotientRemainder(F.n, F.d);
  const masses: Formula[] = [];
  for (const [k, c] of quotient.entries()) {
    if (!c[0]) continue;
    const l = literal(c);
    if (l === undefined) return;
    masses.push(product([l, ["Dirac", k, 0]]));
  }
  let causalPart: Formula | undefined;
  if (!isZero(remainder)) {
    const proper: Fraction = { n: remainder, d: F.d };
    const factors = factorDenominator(F.d);
    if (!factors) return;
    const modes = proposeModes(proper, factors);
    if (!modes?.length) return;
    const parts = modes.map((m) => modeFormula(m, t));
    if (parts.some((p) => p === undefined)) return;
    const body: Formula =
      parts.length === 1 ? parts[0]! : ["Add", ...(parts as Formula[])];
    causalPart = ["Which", ["Less", t, 0], 0, "True", body];
  }
  const pieces = [...masses, ...(causalPart ? [causalPart] : [])];
  if (!pieces.length) return;
  const value: Formula = pieces.length === 1 ? pieces[0] : ["Add", ...pieces];
  const domains = { [s]: "complex", [t]: "real" };

  // Regular causal part: exact transform of every submitted mode.
  function regular(v: Formula):
    | { total: Fraction; bounds: Formula[]; modes: number }
    | Verdict {
    const b = branch(v, t);
    if (b === undefined) return open("causal_time_support");
    const list = terms(b);
    if (!list?.length || list.length > 64) return open("transformable_time_modes");
    let total: Fraction = { n: [zero], d: [one] };
    let rationalBound: Rational | undefined;
    const bounds: Formula[] = [];
    for (const term of list) {
      const f = termTransform(term, t);
      if (!f) return open("transformable_time_modes");
      total = sum(total, f);
      // Each mode is absolutely integrable against e^(−st) for Re(s) beyond
      // its growth rate: a for e^(at) modes, a + ω for hyperbolic ones.
      let inner: Formula = term;
      while (node(inner, "Negate", 1)) inner = inner[1];
      const p = parseTerm(inner, t)!;
      const hyperbolic = p.wave?.head.endsWith("h");
      // A rational bound is kept as a single maximum; a bound a + √e from a
      // hyperbolic mode with an irrational frequency is listed on its own.
      const w = hyperbolic ? sqrtOf(p.wave!.square)! : undefined;
      if (!w || w.rational) {
        const b = w ? plus(p.a, w.rational!) : p.a;
        const greater = (x: Rational, y: Rational) => x[0] * y[1] > y[0] * x[1];
        if (!rationalBound || greater(b, rationalBound)) rationalBound = b;
      } else {
        const bound: Formula = p.a[0] ? ["Add", literal(p.a)!, w.formula] : w.formula;
        if (!bounds.some((x) => same(x, bound))) bounds.push(bound);
      }
    }
    if (rationalBound) bounds.unshift(literal(rationalBound)!);
    return { total, bounds, modes: list.length };
  }

  // A Dirac term c·δ^(k)_0, with c rational.
  function mass(term: Formula): [number, Rational] | undefined {
    let sign: Rational = one;
    while (node(term, "Negate", 1)) {
      sign = negative(sign);
      term = term[1];
    }
    let c: Rational = sign,
      k: number | undefined;
    for (const f of factorsOf(term)) {
      const q = constantOf(f);
      if (q) c = times(c, q);
      else if (
        node(f, "Dirac", 2) &&
        f[2] === 0 &&
        typeof f[1] === "number" &&
        Number.isInteger(f[1]) &&
        f[1] >= 0 &&
        f[1] <= 2 * maximumDegree &&
        k === undefined
      )
        k = f[1];
      else return;
    }
    return k === undefined ? undefined : [k, c];
  }

  function assess(v: unknown): Verdict {
    const all = terms(translate(v as Formula));
    if (!all?.length || all.length > 64) return open("transformable_time_modes");
    let total: Fraction = { n: [zero], d: [one] };
    let bounds: Formula[] = [],
      modes = 0,
      masses = 0,
      causal = 0;
    for (const term of all) {
      const m = mass(term);
      if (m) {
        const [k, c] = m;
        const monomial: Polynomial = [...Array(k).fill(zero), c];
        total = sum(total, { n: monomial, d: [one] });
        masses++;
        continue;
      }
      if (++causal > 1) return open("causal_time_support");
      const r = regular(term);
      if ("status" in r) return r;
      total = sum(total, r.total);
      bounds = r.bounds;
      modes = r.modes;
    }
    if (!sameFraction(total, F))
      return open(
        "forward_transform_identity",
        "The exact transform of the submitted terms differs from the requested rational function.",
      );
    return {
      status: "proven",
      reason:
        (masses
          ? "Each Dirac term c·δ^(k) at 0 transforms to c·s^k: with the lower limit 0⁻, ⟨δ^(k)_0, e^(−st)⟩ = (−1)^k (d/dt)^k e^(−st) at t=0 = s^k. "
          : "") +
        (causal
          ? "Each submitted mode t^j e^(at), possibly times cos, sin, cosh or sinh of ωt, has an exact unilateral transform. "
          : "") +
        "The sum, reduced over Q, equals the requested rational function" +
        (causal
          ? " on the half-plane where every mode converges absolutely. Lerch's theorem gives uniqueness almost everywhere among causal piecewise-continuous functions of exponential order."
          : " for every s."),
      artifact: {
        convention: "unilateral",
        support: ["GreaterEqual", t, 0],
        absoluteConvergence: causal
          ? ["Greater", ["Real", s], bounds.length === 1 ? bounds[0] : ["Max", ...bounds]]
          : "True",
        modes,
        ...(masses
          ? {
              distributions: {
                lowerLimit: "0-",
                rule: "L{δ^(k)_0} = s^k",
                derivation: "⟨δ^(k)_0, φ⟩ = (−1)^k φ^(k)(0) with φ(t) = e^(−st)",
                heads: "provisional OpenSymbolicRules distributions profile: [\"Dirac\", k, a]",
                osrRule: null,
                terms: masses,
              },
            }
          : {}),
        method: "exact transform of every submitted term, compared over Q(s)",
      },
    };
  }
  return { value, assess, domains };
}
