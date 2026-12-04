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
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  add,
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
  binomial,
  constantOf,
  degree,
  divides,
  factorDenominator,
  factorial,
  factorsOf,
  fractionFormula,
  fractionOf,
  inverse,
  isZero,
  maximumDegree,
  negative,
  node,
  overSqrt,
  power,
  product,
  rationalPower,
  same,
  sameFraction,
  scalePoly,
  solve,
  sqrtOf,
  sum,
  terms,
  type Fraction,
  type Factor,
} from "./rational-functions.ts";

const open = (id: string, reason?: string): Verdict => ({
  status: "unchecked",
  open: [id],
  reason:
    reason ??
    "The submitted inverse has an open support or forward-transform obligation.",
});

function shifted(alpha: Rational): Polynomial {
  return [negative(alpha), one];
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
  const k = overSqrt(c, e);
  return k === undefined ? undefined : product([k, tj, growth, wave]);
}

function linearRate(v: Formula, t: string): Rational | undefined {
  const T = new SparseRing([t], "lex");
  const p = expand(T, v);
  if (!p || p.terms.some(([[e]]) => e !== 1)) return;
  return p.terms[0]?.[1] ?? zero;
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

/** Exact transform of a list of regular modes, with the bounds of Re(s). */
function transformModes(
  list: Formula[],
  t: string,
): { total: Fraction; bounds: Formula[]; modes: number } | undefined {
  let total: Fraction = { n: [zero], d: [one] };
  let rationalBound: Rational | undefined;
  const bounds: Formula[] = [];
  for (const term of list) {
    const f = termTransform(term, t);
    if (!f) return;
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

/** A Dirac term c·δ^(k)_0, with c rational. */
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
const diracArtifact = (masses: number) => ({
  lowerLimit: "0-",
  rule: "L{δ^(k)_0} = s^k",
  derivation: "⟨δ^(k)_0, φ⟩ = (−1)^k φ^(k)(0) with φ(t) = e^(−st)",
  heads: "provisional OpenSymbolicRules distributions profile: [\"Dirac\", k, a]",
  osrRule: null,
  osrDocument:
    "OpenSymbolicRules Specification e7abe3d, docs/distributions-profile.md (draft, rules unproved)",
  terms: masses,
});
const halfPlane = (s: string, bounds: Formula[]): Formula => [
  "Greater",
  ["Real", s],
  bounds.length === 1 ? bounds[0] : ["Max", ...bounds],
];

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

  function regular(v: Formula) {
    const b = branch(v, t);
    if (b === undefined) return open("causal_time_support");
    const list = terms(b);
    if (!list?.length || list.length > 64) return open("transformable_time_modes");
    return transformModes(list, t) ?? open("transformable_time_modes");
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
        absoluteConvergence: causal ? halfPlane(s, bounds) : "True",
        modes,
        ...(masses ? { distributions: diracArtifact(masses) } : {}),
        method: "exact transform of every submitted term, compared over Q(s)",
      },
    };
  }
  return { value, assess, domains };
}

/**
 * Forward unilateral Laplace transform of a combination of Dirac terms at 0
 * and modes t^j e^(at)·{1, cos, sin, cosh, sinh}(ωt). The result is the
 * rational function with its half-plane of absolute convergence; the checker
 * recomputes the exact transform and compares over Q(s).
 */
export function rationalForwardLaplace(source: Record<string, unknown>) {
  if (
    !node(source.command, "LaplaceTransform", 3) ||
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "convention"].includes(k),
    ) ||
    (source.convention !== undefined && source.convention !== "unilateral") ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  const [, input, t0, s0] = source.command as readonly [string, Formula, unknown, unknown];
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
  // A causal Which(t<0, 0, True, f) and a plain f have the same transform.
  const f = translate(input);
  const body = branch(f, t) ?? f;
  const list = terms(body);
  if (!list?.length || list.length > 64) return;
  const masses: [number, Rational][] = [],
    modes: Formula[] = [];
  for (const term of list) {
    const m = mass(term);
    if (m) masses.push(m);
    else modes.push(term);
  }
  const regularPart = modes.length ? transformModes(modes, t) : undefined;
  if (modes.length && !regularPart) return;
  let F: Fraction = regularPart?.total ?? { n: [zero], d: [one] };
  for (const [k, c] of masses)
    F = sum(F, { n: [...Array(k).fill(zero), c] as Polynomial, d: [one] });
  if (isZero(F.n)) return;
  const formula = fractionFormula(F, s);
  if (formula === undefined) return;
  const condition = regularPart ? halfPlane(s, regularPart.bounds) : undefined;
  const value: Formula = condition
    ? ["ConditionalExpression", formula, condition]
    : formula;
  const domains = { [s]: "complex", [t]: "real" };
  function assess(candidate: unknown): Verdict {
    let c = translate(candidate as Formula);
    if (condition) {
      if (!node(c, "ConditionalExpression", 2) || !same(c[2], translate(condition)))
        return open(
          "laplace_half_plane",
          "State the transform with its exact half-plane of absolute convergence.",
        );
      c = c[1] as Formula;
    }
    const G = fractionOf(c, s);
    if (!G || !sameFraction(G, F))
      return open(
        "forward_transform_identity",
        "The submitted rational function differs from the exact transform of the input.",
      );
    return {
      status: "proven",
      reason:
        (masses.length
          ? "Each Dirac term c·δ^(k) at 0 transforms to c·s^k (lower limit 0⁻). "
          : "") +
        (modes.length
          ? "Each mode t^j e^(at), possibly times cos, sin, cosh or sinh of ωt, has an exact unilateral transform, absolutely convergent on the stated half-plane. "
          : "") +
        "Their sum, reduced over Q, equals the submitted rational function.",
      artifact: {
        convention: "unilateral",
        absoluteConvergence: condition ?? "True",
        ...(masses.length ? { distributions: diracArtifact(masses.length) } : {}),
        method: "exact transform of every input term, compared over Q(s)",
      },
    };
  }
  return { value, assess, domains };
}
