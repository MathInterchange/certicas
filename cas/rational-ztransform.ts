// Unilateral Z-transform X(z) = Σ_{n≥0} x[n] z^(−n) of sequences built from
// Kronecker deltas δ[n−k], n^j a^n and n^j ρ^n cos(nθ), n^j ρ^n sin(nθ), and
// the inverse transform of rational functions whose denominator splits over Q
// into linear and quadratic factors.
//
// Every mode has an exact rational transform: z^(−k), (−z d/dz)^j z/(z−a),
// and (−z d/dz)^j applied to z(z−p/2)/(z²−pz+q) or β z/(z²−pz+q), with
// p = 2ρ cos θ, q = ρ² and β = ρ sin θ. The checker parses the submitted
// expression, transforms every term exactly and compares with the other side
// over Q(z). The proposer of the inverse finds the modes by an
// undetermined-coefficient system; the checker does not rely on it.
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  add,
  gcdPoly,
  multiply,
  one,
  plus,
  quotientRemainder,
  times,
  zero,
  type Polynomial,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
import {
  constantOf,
  degree,
  divides,
  factorDenominator,
  factorsOf,
  fractionOf,
  inverse,
  isZero,
  maximumDegree,
  negative,
  node,
  overSqrt,
  power,
  product,
  reduce,
  same,
  sameFraction,
  scalePoly,
  sqrtOf,
  sum,
  terms,
  type Fraction,
} from "./rational-functions.ts";

const maximumOrder = 12;
const open = (id: string, reason?: string): Verdict => ({
  status: "unchecked",
  open: [id],
  reason:
    reason ??
    "The submitted expression has an open Z-transform obligation.",
});
const greater = (x: Rational, y: Rational) => x[0] * y[1] > y[0] * x[1];
const abs = (x: Rational): Rational => (x[0] < 0n ? negative(x) : x);
// Rationals hold bigints, so compare them arithmetically rather than as JSON.
const eq = (x: Rational, y: Rational) => x[0] * y[1] === y[0] * x[1];

// --- Exact transforms of the modes ------------------------------------------

function derivative(p: Polynomial): Polynomial {
  return p.length < 2
    ? [zero]
    : p.slice(1).map((c, i) => times(c, [BigInt(i + 1), 1n]));
}
/** −z d/dz applied to a rational function of z. */
function eulerOperator({ n, d }: Fraction): Fraction {
  const z: Polynomial = [zero, one];
  const num = add(multiply(derivative(n), d), scalePoly(multiply(n, derivative(d)), [-1n, 1n]));
  return reduce({ n: scalePoly(multiply(z, num), [-1n, 1n]), d: multiply(d, d) });
}
function repeat(f: Fraction, j: number): Fraction {
  for (let i = 0; i < j; i++) f = eulerOperator(f);
  return f;
}
const kronecker = (k: number): Fraction => ({ n: [one], d: power([zero, one], k) });
/** Z{n^j a^n} = (−z d/dz)^j z/(z−a). */
const geometric = (a: Rational, j: number): Fraction =>
  repeat({ n: [zero, one], d: [negative(a), one] }, j);
/** Z{n^j ρ^n cos nθ} and Z{n^j ρ^n sin nθ}/β, with p = 2ρcosθ, q = ρ². */
function oscillating(half: Rational, q: Rational, j: number, odd: boolean): Fraction {
  const quadratic: Polynomial = [q, times(half, [-2n, 1n]), one];
  const n: Polynomial = odd ? [zero, one] : [zero, negative(half), one];
  return repeat(reduce({ n, d: quadratic }), j);
}

// --- Parsing a sequence -------------------------------------------------------

// A real number r·√e with rational r and e (e = 1 when rational).
type Surd = { r: Rational; e: Rational };
function surdOf(v: Formula): Surd | undefined {
  const k = constantOf(v);
  if (k) return { r: k, e: one };
  let r: Rational = one,
    e: Rational = one,
    roots = 0;
  for (const f of factorsOf(v)) {
    const c = constantOf(f);
    if (c) r = times(r, c);
    else if (node(f, "Sqrt", 1) && roots++ === 0) {
      const x = constantOf(f[1]);
      if (!x || x[0] <= 0n) return;
      e = x;
    } else return;
  }
  return { r, e };
}
// cos θ for θ = Arccos(X) or a rational multiple of π with a known cosine.
const knownCosines: [Rational, Surd][] = [
  [[1n, 2n], { r: [0n, 1n], e: one }],
  [[1n, 3n], { r: [1n, 2n], e: one }],
  [[2n, 3n], { r: [-1n, 2n], e: one }],
  [[1n, 4n], { r: [1n, 2n], e: [2n, 1n] }],
  [[3n, 4n], { r: [-1n, 2n], e: [2n, 1n] }],
  [[1n, 6n], { r: [1n, 2n], e: [3n, 1n] }],
  [[5n, 6n], { r: [-1n, 2n], e: [3n, 1n] }],
];
/** k when v = k·π with rational k. */
function piMultiple(v: Formula): Rational | undefined {
  if (v === "Pi") return one;
  if (node(v, "Negate", 1)) {
    const k = piMultiple(v[1] as Formula);
    return k && negative(k);
  }
  if (node(v, "Divide", 2)) {
    const k = piMultiple(v[1] as Formula),
      d = constantOf(v[2] as Formula);
    return k && d && d[0] ? times(k, inverse(d)) : undefined;
  }
  if (!node(v, "Multiply")) return;
  let k: Rational = one,
    pi: Rational | undefined;
  for (const f of factorsOf(v)) {
    const c = constantOf(f);
    if (c) k = times(c, k);
    else if (!pi && (pi = piMultiple(f))) continue;
    else return;
  }
  return pi && times(k, pi);
}
function cosineOf(theta: Formula): { cos: Surd; formula: Formula } | undefined {
  if (node(theta, "Arccos", 1)) {
    const x = surdOf(theta[1] as Formula);
    return x && { cos: x, formula: theta };
  }
  const k = piMultiple(theta);
  if (!k) return;
  const entry = knownCosines.find(([m]) => eq(m, k));
  return entry && { cos: entry[1], formula: theta };
}
type Term =
  | { kind: "delta"; c: Rational; k: number }
  | { kind: "geometric"; c: Rational; a: Rational; j: number }
  | { kind: "oscillating"; c: Rational; radicand: Rational; half: Rational; q: Rational; j: number; odd: boolean };
function parseTerm(term: Formula, n: string): Term | undefined {
  let sign: Rational = one;
  while (node(term, "Negate", 1)) {
    sign = negative(sign);
    term = term[1] as Formula;
  }
  let c: Rational = sign,
    radicand: Rational = one,
    j = 0,
    base: Surd | undefined,
    wave: { head: string; cos: Surd } | undefined,
    delta: number | undefined;
  for (const f of factorsOf(term)) {
    const k = constantOf(f);
    if (k) c = times(c, k);
    else if (node(f, "Sqrt", 1)) {
      const e = constantOf(f[1] as Formula);
      if (!e || e[0] <= 0n) return;
      radicand = times(radicand, e);
    } else if (f === n) j++;
    else if (node(f, "Power", 2) && f[1] === n) {
      if (typeof f[2] !== "number" || !Number.isInteger(f[2]) || f[2] < 1 || f[2] > maximumOrder) return;
      j += f[2];
    } else if (node(f, "Power", 2) && f[2] === n && !base) {
      base = surdOf(f[1] as Formula);
      if (!base || !base.r[0]) return;
    } else if (node(f, "KroneckerDelta", 2) && f[1] === n && delta === undefined) {
      const k = f[2];
      if (typeof k !== "number" || !Number.isInteger(k) || k < 0 || k > maximumDegree) return;
      delta = k;
    } else if ((node(f, "Cos", 1) || node(f, "Sin", 1)) && !wave) {
      const parts = factorsOf(f[1] as Formula);
      const at = parts.indexOf(n);
      if (at < 0) return;
      const rest = parts.filter((_, i) => i !== at);
      const theta = cosineOf(rest.length === 1 ? rest[0] : ["Multiply", ...rest]);
      if (!theta) return;
      wave = { head: f[0] as string, cos: theta.cos };
    } else return;
  }
  if (delta !== undefined) {
    if (j || base || wave || !eq(radicand, one)) return;
    return { kind: "delta", c, k: delta };
  }
  if (j > maximumOrder) return;
  if (!wave) {
    if (base && !eq(base.e, one)) return; // an irrational ratio has no rational transform
    if (!eq(radicand, one)) {
      const r = rationalSquareRoot(radicand);
      if (!r) return;
      c = times(c, r);
    }
    return { kind: "geometric", c, a: base ? base.r : one, j };
  }
  // ρ = base (1 when absent), p/2 = ρ cos θ must be rational, q = ρ².
  const rho: Surd = base ?? { r: one, e: one };
  // cos θ = 0 gives p = 0 whatever the radicands; otherwise √(e_ρ e_cos) must be rational.
  const s = wave.cos.r[0] ? rationalSquareRoot(times(rho.e, wave.cos.e)) : one;
  if (!s) return;
  const half = times(times(rho.r, wave.cos.r), s);
  const q = times(times(rho.r, rho.r), rho.e);
  if (!greater(q, times(half, half))) return; // θ must lie strictly in (0, π)
  if (rho.r[0] < 0n) return;
  return {
    kind: "oscillating",
    c,
    radicand,
    half,
    q,
    j,
    odd: wave.head === "Sin",
  };
}
type Transformed = { total: Fraction; radius: Formula[] };
/** Exact transform of a submitted sequence, and the bounds of |z|. */
function transformSequence(f: Formula, n: string): Transformed | undefined {
  const list = terms(f);
  if (!list?.length || list.length > 64) return;
  let total: Fraction = { n: [zero], d: [one] };
  let rationalRadius: Rational | undefined;
  const radius: Formula[] = [];
  const bound = (b: Rational) => {
    if (!rationalRadius || greater(b, rationalRadius)) rationalRadius = b;
  };
  for (const term of list) {
    const t = parseTerm(term, n);
    if (!t) return;
    if (t.kind === "delta") {
      total = sum(total, { n: [t.c], d: kronecker(t.k).d });
      bound([0n, 1n]);
    } else if (t.kind === "geometric") {
      const g = geometric(t.a, t.j);
      total = sum(total, { n: scalePoly(g.n, t.c), d: g.d });
      bound(abs(t.a));
    } else {
      const beta2 = plus(t.q, negative(times(t.half, t.half)));
      // cos modes need a rational coefficient; sin modes need c·√radicand·β rational.
      const factor = t.odd
        ? rationalSquareRoot(times(t.radicand, beta2))
        : rationalSquareRoot(t.radicand);
      if (!factor) return;
      const o = oscillating(t.half, t.q, t.j, t.odd);
      total = sum(total, { n: scalePoly(o.n, times(t.c, factor)), d: o.d });
      const rho = sqrtOf(t.q)!;
      if (rho.rational) bound(rho.rational);
      else if (!radius.some((x) => same(x, rho.formula))) radius.push(rho.formula);
    }
  }
  if (rationalRadius && (rationalRadius[0] || !radius.length))
    radius.unshift(literal(rationalRadius)!);
  return { total, radius };
}
const region = (z: string, radius: Formula[]): Formula => [
  "Greater",
  ["Abs", z],
  radius.length === 1 ? radius[0] : ["Max", ...radius],
];

// --- Formulas ----------------------------------------------------------------

function polynomialFormula(p: Polynomial, z: string): Formula | undefined {
  const parts: Formula[] = [];
  for (let e = p.length - 1; e >= 0; e--) {
    if (!p[e][0]) continue;
    const c = literal(p[e]);
    if (c === undefined) return;
    parts.push(product([c, e === 0 ? 1 : e === 1 ? z : ["Power", z, e]]));
  }
  return parts.length === 0 ? 0 : parts.length === 1 ? parts[0] : ["Add", ...parts];
}
function fractionFormula({ n, d }: Fraction, z: string): Formula | undefined {
  const a = polynomialFormula(n, z),
    b = polynomialFormula(d, z);
  if (a === undefined || b === undefined) return;
  return degree(d) === 0 && eq(d[0], one) ? a : ["Divide", a, b];
}
// θ with cos θ = (p/2)/ρ, written as a rational multiple of π when known.
function angle(half: Rational, q: Rational): Formula | undefined {
  const rho = sqrtOf(q);
  if (!rho) return;
  // cos θ = half/ρ = (half/q)·√q when ρ is irrational.
  const cos: Surd = rho.rational
    ? { r: times(half, inverse(rho.rational)), e: one }
    : { r: times(half, inverse(q)), e: q };
  for (const [m, c] of knownCosines) {
    // Compare r·√e with c.r·√c.e: both squared and with the same sign.
    const left = times(times(cos.r, cos.r), cos.e),
      right = times(times(c.r, c.r), c.e);
    if (eq(left, right) && cos.r[0] * c.r[0] >= 0n && (cos.r[0] !== 0n) === (c.r[0] !== 0n))
      return product([literal(m)!, "Pi"]);
  }
  const x = (() => {
    if (eq(cos.e, one)) return literal(cos.r);
    const root = sqrtOf(cos.e)!;
    const r = literal(cos.r);
    return r === undefined ? undefined : product([r, root.formula]);
  })();
  return x === undefined ? undefined : ["Arccos", x];
}

// --- Inverse proposer ---------------------------------------------------------

type Mode =
  | { kind: "delta"; k: number }
  | { kind: "geometric"; a: Rational; j: number }
  | { kind: "oscillating"; half: Rational; q: Rational; j: number; odd: boolean };
function modeTransform(m: Mode): Fraction {
  return m.kind === "delta"
    ? kronecker(m.k)
    : m.kind === "geometric"
      ? geometric(m.a, m.j)
      : oscillating(m.half, m.q, m.j, m.odd);
}
function lcm(a: Polynomial, b: Polynomial): Polynomial {
  return quotientRemainder(multiply(a, b), gcdPoly(a, b)).quotient;
}
/** Row-reduce a consistent, possibly overdetermined system with a unique solution. */
function solveExact(matrix: Rational[][], rhs: Rational[], unknowns: number) {
  const a = matrix.map((row, i) => [...row, rhs[i]]);
  let row = 0;
  for (let col = 0; col < unknowns; col++) {
    const pivot = a.findIndex((r, i) => i >= row && r[col][0] !== 0n);
    if (pivot < 0) return;
    [a[row], a[pivot]] = [a[pivot], a[row]];
    const inv = inverse(a[row][col]);
    a[row] = a[row].map((x) => times(x, inv));
    for (let i = 0; i < a.length; i++) {
      if (i === row || !a[i][col][0]) continue;
      const f = a[i][col];
      a[i] = a[i].map((x, k) => plus(x, negative(times(f, a[row][k]))));
    }
    row++;
  }
  if (a.slice(row).some((r) => r[unknowns][0])) return;
  return a.slice(0, unknowns).map((r) => r[unknowns]);
}
function proposeSequence(X: Fraction) {
  // X(z)/z = N/(zD): its poles give the modes, z = 0 gives Kronecker deltas.
  const zD = multiply([zero, one], X.d);
  const factors = factorDenominator(zD);
  if (!factors) return;
  const modes: Mode[] = [];
  for (const f of factors)
    for (let j = 0; j < f.m; j++) {
      if (f.kind === "linear")
        modes.push(f.a[0] ? { kind: "geometric", a: f.a, j } : { kind: "delta", k: j });
      else {
        // (z−α)² + δ: q = α² + δ, p/2 = α.
        const q = plus(times(f.alpha, f.alpha), f.delta);
        if (f.delta[0] <= 0n) return; // real irrational roots: not a rational ratio
        for (const odd of [false, true])
          modes.push({ kind: "oscillating", half: f.alpha, q, j, odd });
      }
    }
  const transforms = modes.map(modeTransform);
  let common = X.d;
  for (const t of transforms) common = lcm(common, t.d);
  const size = degree(common) + 1;
  const column = (f: Fraction) => {
    const p = multiply(f.n, divides(f.d, common)!);
    return Array.from({ length: size }, (_, i) => p[i] ?? zero);
  };
  const columns = transforms.map(column);
  const matrix = Array.from({ length: size }, (_, i) => columns.map((c) => c[i]));
  const c = solveExact(matrix, column(X), modes.length);
  return c && modes.map((m, i) => ({ mode: m, c: c[i] })).filter((x) => x.c[0]);
}
function modeFormula({ mode, c }: { mode: Mode; c: Rational }, n: string): Formula | undefined {
  const k = literal(c);
  if (k === undefined) return;
  if (mode.kind === "delta") return product([k, ["KroneckerDelta", n, mode.k]]);
  const nj: Formula = mode.j === 0 ? 1 : mode.j === 1 ? n : ["Power", n, mode.j];
  if (mode.kind === "geometric") {
    const a = literal(mode.a);
    if (a === undefined) return;
    return product([k, nj, eq(mode.a, one) ? 1 : ["Power", a, n]]);
  }
  const rho = sqrtOf(mode.q),
    theta = angle(mode.half, mode.q);
  if (!rho || !theta) return;
  const growth: Formula = rho.rational && eq(rho.rational, one) ? 1 : ["Power", rho.formula, n];
  const wave: Formula = [mode.odd ? "Sin" : "Cos", product([n, theta])];
  if (!mode.odd) return product([k, nj, growth, wave]);
  // c·(ρ^n sin nθ)/β with β² = q − (p/2)².
  const beta2 = plus(mode.q, negative(times(mode.half, mode.half)));
  const beta = sqrtOf(beta2);
  if (!beta) return;
  if (beta.rational) {
    const l = literal(times(c, inverse(beta.rational)));
    return l === undefined ? undefined : product([l, nj, growth, wave]);
  }
  const l = overSqrt(c, beta2);
  return l === undefined ? undefined : product([l, nj, growth, wave]);
}

// --- Requests ----------------------------------------------------------------

function variables(source: Record<string, unknown>, head: string) {
  if (
    !node(source.command, head, 3) ||
    Object.keys(source).some((k) => !["command", "domains", "premises", "convention"].includes(k)) ||
    (source.convention !== undefined && source.convention !== "unilateral") ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  const [, input, a, b] = source.command as readonly [string, Formula, unknown, unknown];
  const [n, z] = head === "ZTransform" ? [a, b] : [b, a];
  if (
    typeof n !== "string" ||
    typeof z !== "string" ||
    n === z ||
    ![n, z].every((v) => /^[a-z][a-z0-9]*$/.test(v))
  )
    return;
  if (
    source.domains !== undefined &&
    (!source.domains ||
      typeof source.domains !== "object" ||
      Array.isArray(source.domains) ||
      Object.entries(source.domains).some(
        ([v, d]) => !((v === n && d === "integer") || (v === z && d === "complex")),
      ))
  )
    return;
  return { input, n: n as string, z: z as string };
}
const reason =
  "Each term is a Kronecker delta δ[n−k], n^j a^n or n^j ρ^n cos/sin(nθ); its unilateral transform is z^(−k) or (−z d/dz)^j applied to z/(z−a), z(z−ρcosθ)/(z²−2ρcosθ z+ρ²) or ρ sinθ z/(z²−2ρcosθ z+ρ²). The sum, reduced over Q, is compared exactly with the rational side. The series converges absolutely for |z| larger than every |a| and ρ, and the coefficients of a power series in 1/z are unique.";

/** Forward: ZTransform[x, n, z] for sums of the supported modes. */
export function rationalZTransform(source: Record<string, unknown>) {
  const v = variables(source, "ZTransform");
  if (!v) return;
  const { input, n, z } = v;
  const t = transformSequence(translate(input), n);
  if (!t) return;
  const X = t.total;
  const formula = fractionFormula(X, z);
  if (formula === undefined) return;
  const condition = region(z, t.radius);
  const value: Formula = ["ConditionalExpression", formula, condition];
  function assess(candidate: unknown): Verdict {
    const c = translate(candidate as Formula);
    if (!node(c, "ConditionalExpression", 2) || !same(c[2], translate(condition)))
      return open("z_transform_region", "State the transform with its exact region of convergence.");
    const F = fractionOf(c[1] as Formula, z);
    if (!F || !sameFraction(F, X)) return open("z_transform_identity");
    return {
      status: "proven",
      reason,
      artifact: { convention: "unilateral", region: condition, method: "exact transform of every term, compared over Q(z)" },
    };
  }
  return { value, assess, domains: { [n]: "integer", [z]: "complex" } };
}

/** Inverse: InverseZTransform[X, z, n] for rational X with deg N ≤ deg D. */
export function rationalInverseZTransform(source: Record<string, unknown>) {
  const v = variables(source, "InverseZTransform");
  if (!v) return;
  const { input, n, z } = v;
  const parsed = fractionOf(translate(input), z);
  if (!parsed || isZero(parsed.n) || degree(parsed.d) > maximumDegree || degree(parsed.n) > degree(parsed.d))
    return;
  const X: Fraction = parsed;
  const modes = proposeSequence(X);
  if (!modes?.length) return;
  const parts = modes.map((m) => modeFormula(m, n));
  if (parts.some((p) => p === undefined)) return;
  const value: Formula = parts.length === 1 ? parts[0]! : ["Add", ...(parts as Formula[])];
  function assess(candidate: unknown): Verdict {
    const t = transformSequence(translate(candidate as Formula), n);
    if (!t) return open("transformable_sequence_modes");
    if (!sameFraction(t.total, X))
      return open("z_transform_identity", "The exact transform of the submitted sequence differs from the requested rational function.");
    return {
      status: "proven",
      reason,
      artifact: {
        convention: "unilateral",
        support: ["GreaterEqual", n, 0],
        region: region(z, t.radius),
        method: "exact transform of every submitted term, compared over Q(z)",
      },
    };
  }
  return { value, assess, domains: { [n]: "integer", [z]: "complex" } };
}
