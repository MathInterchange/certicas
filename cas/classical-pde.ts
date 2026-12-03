import { rectanglePoisson } from "./rectangle-poisson.ts";
import { polynomialWave } from "./wave.ts";
// Exact classical solutions on the plane (transport) and a finite rod (heat).
import { type Formula, literal } from "./logarithmic.ts";
import {
  type Rational,
  rational,
  plus,
  times,
  format,
  zero,
  one,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const neg = (r: Rational): Rational => [-r[0], r[1]];
const minus = (a: Rational, b: Rational) => plus(a, neg(b));
const div = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const equal = (a: Rational, b: Rational) => !minus(a, b)[0];
const is = (
  v: unknown,
  h: string,
  arity: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === arity + 1;
function num(v: unknown): Rational | undefined {
  if (typeof v === "number" && Number.isSafeInteger(v))
    return rational(BigInt(v));
  if (is(v, "Negate", 1)) {
    const n = num(v[1]);
    return n && neg(n);
  }
  if (is(v, "Divide", 2) || is(v, "Rational", 2)) {
    const a = num(v[1]),
      b = num(v[2]);
    if (a && b?.[0]) return div(a, b);
  }
}
function expr(r: Rational): Formula {
  const v = literal(r);
  if (v === undefined)
    throw RangeError("PDE coefficient exceeds the MathJSON literal budget");
  return v;
}
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const scale = (r: Rational, f: Formula) => mul(expr(r), f);
const coord = (r: Rational) => ({
  numerator: String(r[0]),
  denominator: String(r[1]),
});
function open(id: string, artifact?: unknown): Verdict {
  return {
    status: "unchecked",
    reason: "The submitted classical PDE solution has an open obligation.",
    open: [id],
    artifact,
  };
}

// Collect exact affine coefficients, including a constant term. Only scalar
// multiples of the specified atoms are admitted; cancellation cannot hide poles.
function linear(f: unknown, atoms: readonly Formula[]): Rational[] | undefined {
  const pos = atoms.findIndex((a) => same(a, f)),
    z = () => Array<Rational>(atoms.length + 1).fill(zero);
  if (pos >= 0) {
    const v = z();
    v[pos] = one;
    return v;
  }
  const k = num(f);
  if (k) {
    const v = z();
    v[atoms.length] = k;
    return v;
  }
  if (is(f, "Add", 2) || is(f, "Subtract", 2)) {
    const l = linear(f[1], atoms),
      r = linear(f[2], atoms);
    if (l && r)
      return l.map((a, i) => (f[0] === "Add" ? plus(a, r[i]) : minus(a, r[i])));
  }
  if (is(f, "Negate", 1)) return linear(f[1], atoms)?.map(neg);
  if (is(f, "Multiply", 2)) {
    for (const [a, b] of [
      [f[1], f[2]],
      [f[2], f[1]],
    ]) {
      const c = num(a);
      if (c) return linear(b, atoms)?.map((r) => times(c, r));
    }
  }
  if (is(f, "Divide", 2)) {
    const k = num(f[2]);
    if (k?.[0]) return linear(f[1], atoms)?.map((r) => div(r, k));
  }
}
type Recipe = {
  dependent: string;
  variables: [string, string];
  equation: readonly [string, Formula, Formula];
  goal?: unknown;
  initial?: unknown;
  boundary?: unknown;
  spatialInterval?: unknown;
  initialTime?: unknown;
};
function transport(recipe: Recipe, op: Rational[]) {
  const [x, y] = recipe.variables,
    [a, b] = op;
  if (
    (!a[0] && !b[0]) ||
    op[2][0] ||
    op[3][0] ||
    recipe.goal !== "general solution" ||
    recipe.initial !== undefined ||
    recipe.boundary !== undefined ||
    recipe.spatialInterval !== undefined ||
    recipe.initialTime !== undefined
  )
    return;
  let F = "F";
  while ([x, y, recipe.dependent].includes(F)) F += "1";
  const phase = add(scale(neg(b), x), scale(a, y)),
    value: Formula = [F, phase];
  function read(v: unknown) {
    return is(v, F, 1) ? linear(v[1], [x, y]) : undefined;
  }
  function residual(p: Rational[]) {
    return plus(times(a, p[0]), times(b, p[1]));
  }
  function assess(v: unknown): Verdict {
    const p = read(v);
    if (!p) return open("arbitrary_C1_profile");
    const coefficient = residual(p),
      regularity = { domain: "R²", profile: F, class: "C1(R,R)" };
    const obligations = {
      regularity: "proven",
      residual: coefficient[0] ? "refuted" : "proven",
      generality:
        !coefficient[0] && (p[0][0] || p[1][0]) ? "proven" : "unchecked",
      uniqueness: "not claimed",
    };
    const artifact = {
      regularity,
      obligations,
      velocity: [format(a), format(b)],
      phaseGradient: p.slice(0, 2).map(format),
      residualMultiplier: format(coefficient),
    };
    if (coefficient[0])
      return {
        status: "refuted",
        reason:
          "Taking the admissible profile F(w)=w leaves a nonzero transport residual at the origin.",
        point: { [x]: coord(zero), [y]: coord(zero) },
        artifact: { ...artifact, witnessProfile: "identity" },
      };
    if (!p[0][0] && !p[1][0])
      return open("arbitrary_data_on_a_transverse_line", artifact);
    return {
      status: "proven",
      reason:
        "The chain rule gives zero along the constant transport velocity. The nonconstant affine phase has the characteristic lines as its fibers; a transverse line intersects each fiber once, so every classical solution has exactly this arbitrary-profile representation.",
      artifact,
    };
  }
  function post(v: unknown): Formula[] | undefined {
    const p = read(v);
    if (!p || !is(v, F, 1)) return;
    // The workload specializes the arbitrary profile to the square before
    // sampling. Use the derivative of this submitted profile, including its shift.
    return [scale(times(rational(2n), residual(p)), v[1])];
  }
  return { value, assess, post };
}

type Mode = { k: Rational; rate: Rational; amplitude: Rational };
function modes(
  f: unknown,
  x: string,
  t: string,
  t0: Rational,
): Mode[] | undefined {
  const modes = new Map<string, Mode>();
  function collect(term: unknown, weight: Rational): boolean {
    if (is(term, "Add", 2) || is(term, "Subtract", 2))
      return (
        collect(term[1], weight) &&
        collect(term[2], term[0] === "Add" ? weight : neg(weight))
      );
    if (is(term, "Negate", 1)) return collect(term[1], neg(weight));
    if (term === 0) return true;
    let k: Rational | undefined,
      rate: Rational | undefined,
      amplitude = weight;
    function factor(v: unknown): boolean {
      if (is(v, "Multiply", 2)) return factor(v[1]) && factor(v[2]);
      if (is(v, "Negate", 1)) {
        amplitude = neg(amplitude);
        return factor(v[1]);
      }
      const c = num(v);
      if (c) {
        amplitude = times(amplitude, c);
        return true;
      }
      if (is(v, "Divide", 2)) {
        const d = num(v[2]);
        if (!d?.[0]) return false;
        amplitude = div(amplitude, d);
        return factor(v[1]);
      }
      if (is(v, "Sin", 1) && !k) {
        const p = linear(v[1], [x]);
        if (!p || p[1][0]) return false;
        k = p[0];
        return true;
      }
      if (is(v, "Exp", 1) && !rate) {
        const p = linear(v[1], [t]);
        if (!p || !equal(p[1], neg(times(p[0], t0)))) return false;
        rate = p[0];
        return true;
      }
      return false;
    }
    if (!factor(term) || !k) return false;
    if (k[0] < 0n) {
      k = neg(k);
      amplitude = neg(amplitude);
    }
    if (!k[0] || !amplitude[0]) return true;
    rate ??= zero;
    const id = format(k) + ":" + format(rate),
      old = modes.get(id);
    const sum = old ? plus(old.amplitude, amplitude) : amplitude;
    if (sum[0]) modes.set(id, { k, rate, amplitude: sum });
    else modes.delete(id);
    return true;
  }
  return collect(f, one) ? [...modes.values()] : undefined;
}
function modeExpression(
  m: Mode,
  x: Formula,
  t: Formula,
  t0: Rational,
): Formula {
  const elapsed = t0[0] ? add(t, expr(neg(t0))) : t;
  const sine: Formula = x === 0 ? 0 : ["Sin", scale(m.k, x)];
  return scale(
    m.amplitude,
    mul(m.rate[0] ? ["Exp", scale(m.rate, elapsed)] : 1, sine),
  );
}
function initialMismatch(m: Mode[], initial: Mode[]): Mode[] {
  const grouped = new Map<string, Mode>();
  for (const term of [
    ...m,
    ...initial.map((z) => ({ ...z, amplitude: neg(z.amplitude) })),
  ]) {
    const id = format(term.k),
      old = grouped.get(id),
      amplitude = plus(old?.amplitude ?? zero, term.amplitude);
    if (amplitude[0]) grouped.set(id, { ...term, rate: zero, amplitude });
    else grouped.delete(id);
  }
  return [...grouped.values()];
}
function heat(recipe: Recipe, op: Rational[]) {
  const [x, t] = recipe.variables;
  // The recipe gives an initial-boundary problem for forward time, on [0,L].
  if (
    recipe.goal !== undefined ||
    op[0][0] ||
    op[3][0] ||
    !op[1][0] ||
    !op[2][0]
  )
    return;
  const kappa = div(neg(op[2]), op[1]);
  if (kappa[0] <= 0n) return;
  if (
    !Array.isArray(recipe.spatialInterval) ||
    recipe.spatialInterval.length !== 2 ||
    recipe.spatialInterval[0] !== 0
  )
    return;
  const L = recipe.spatialInterval[1],
    length = linear(L, ["Pi"]),
    t0 = num(recipe.initialTime);
  if (!length || length[1][0] || length[0][0] <= 0n || !t0) return;
  if (
    !Array.isArray(recipe.initial) ||
    recipe.initial.length !== 1 ||
    !Array.isArray(recipe.boundary) ||
    recipe.boundary.length !== 2
  )
    return;
  if (
    ![0, L].every((end) =>
      (recipe.boundary as unknown[]).some((eq) =>
        same(eq, ["Equal", [recipe.dependent, end, t], 0]),
      ),
    )
  )
    return;
  const ic = recipe.initial[0];
  if (
    !is(ic, "Equal", 2) ||
    !same(ic[1], [recipe.dependent, x, recipe.initialTime])
  )
    return;
  const initial = modes(ic[2], x, t, t0);
  if (
    !initial ||
    initial.some((m) => m.rate[0] || times(m.k, length[0])[1] !== 1n)
  )
    return;
  const lambda = (k: Rational) => neg(times(kappa, times(k, k)));
  const value = initial.reduce<Formula>(
    (s, m) => add(s, modeExpression({ ...m, rate: lambda(m.k) }, x, t, t0)),
    0,
  );
  const domain = {
    space: [0, L],
    time: ["GreaterEqual", t, expr(t0)],
    class:
      "C²,¹ on the interior, continuous on each closed finite-time cylinder",
  };
  function compare(v: unknown) {
    const parsed = modes(v, x, t, t0!);
    if (!parsed) return;
    const residual = parsed
      .map((m) => ({
        ...m,
        amplitude: times(m.amplitude, minus(m.rate, lambda(m.k))),
      }))
      .filter((m) => m.amplitude[0]);
    const icResidual = initialMismatch(parsed, initial!);
    const rightBoundary = parsed.every((m) => times(m.k, length![0])[1] === 1n);
    return { parsed, residual, icResidual, rightBoundary };
  }
  // Choose 0<x<L with 0<k*x<=1 for every term. All sines and exponential
  // factors are then positive. A common coefficient sign gives a rational witness.
  function point(terms: Mode[], time: Rational) {
    if (
      !terms.length ||
      !terms.every((m) => m.amplitude[0] > 0n === terms[0].amplitude[0] > 0n)
    )
      return;
    const bound = terms.reduce((max, m) => {
      const ceiling = (m.k[0] + m.k[1] - 1n) / m.k[1];
      return ceiling > max ? ceiling : max;
    }, 1n);
    const [l, den] = length![0],
      s = rational(1n, 1n + bound + den / l);
    return { [x]: coord(s), [t]: coord(time) };
  }
  function assess(v: unknown): Verdict {
    const checked = compare(v);
    if (!checked) return open("regular_separated_sine_modes");
    const { residual, icResidual, rightBoundary } = checked;
    const initialPoint = point(icResidual, t0!),
      residualPoint = point(residual, plus(t0!, one));
    const obligations = {
      regularity: "proven",
      residual: residual.length
        ? residualPoint
          ? "refuted"
          : "unchecked"
        : "proven",
      initial: icResidual.length
        ? initialPoint
          ? "refuted"
          : "unchecked"
        : "proven",
      leftBoundary: "proven",
      rightBoundary: rightBoundary ? "proven" : "unchecked",
      uniqueness: "proven",
    };
    const encode = (m: Mode) => ({
      frequency: format(m.k),
      rate: format(m.rate),
      coefficient: format(m.amplitude),
    });
    const artifact = {
      domain,
      obligations,
      uniquenessArgument:
        "The heat maximum principle applied to the difference on each finite closed cylinder gives uniqueness in the stated classical class.",
      diffusivity: format(kappa),
      residualModes: residual.map(encode),
      initialMismatch: icResidual.map(encode),
    };
    if (initialPoint || residualPoint)
      return {
        status: "refuted",
        point: initialPoint ?? residualPoint,
        reason: initialPoint
          ? "The difference from the prescribed initial profile has strict sign at the exact interior coordinate."
          : "The heat residual has strict sign at the exact interior spacetime point.",
        artifact,
      };
    const remaining = Object.entries(obligations)
      .filter(([, s]) => s === "unchecked")
      .map(([id]) => id);
    if (remaining.length)
      return {
        status: "unchecked",
        reason: "One or more modal identities remain open.",
        open: remaining,
        artifact,
      };
    return {
      status: "proven",
      reason:
        "Twice differentiating in space and once in time gives equal mode coefficients after multiplication by the diffusivity. The finite sum has the prescribed initial coefficients and vanishes at both ends.",
      artifact,
    };
  }
  function post(v: unknown): Formula[] | undefined {
    const checked = compare(v);
    if (!checked) return;
    const sum = (ms: Mode[], space: Formula, time: Formula) =>
      ms.reduce<Formula>(
        (a, m) => add(a, modeExpression(m, space, time, t0!)),
        0,
      );
    return [
      sum(checked.residual, x, t),
      sum(checked.icResidual, x, expr(t0!)),
      sum(checked.parsed, 0, t),
      sum(checked.parsed, L, t),
    ];
  }
  return { value, assess, post };
}

export function classicalPde(source: unknown) {
  if (!source || typeof source !== "object" || !("recipe" in source)) return;
  if (
    source.recipe &&
    typeof source.recipe === "object" &&
    "spatialRectangle" in source.recipe
  )
    return rectanglePoisson(
      source as Record<string, unknown>,
      source.recipe as Record<string, unknown>,
    );
  // Further context restrictions could change the domain used to assert generality.
  if (
    ("domains" in source && Object.keys(source.domains ?? {}).length) ||
    ("premises" in source &&
      Array.isArray(source.premises) &&
      source.premises.length)
  )
    return;
  const v = source.recipe;
  if (!v || typeof v !== "object") return;
  if (
    Object.keys(v).some(
      (key) =>
        ![
          "kind",
          "dependent",
          "variables",
          "equation",
          "goal",
          "initial",
          "boundary",
          "spatialInterval",
          "initialTime",
        ].includes(key),
    )
  )
    return;
  const r = v as Recipe & { kind?: unknown };
  if (
    r.kind !== "solve_pde" ||
    !Array.isArray(r.variables) ||
    r.variables.length !== 2 ||
    !is(r.equation, "Equal", 2)
  )
    return;
  const [x, y] = r.variables,
    u = r.dependent;
  if (
    ![u, x, y].every(
      (s) =>
        typeof s === "string" &&
        /^[A-Za-z][A-Za-z0-9_]*$/.test(s) &&
        s !== "Pi",
    ) ||
    new Set([u, x, y]).size !== 3
  )
    return;
  const at: Formula = [u, x, y],
    dx: Formula = ["D", at, x],
    dy: Formula = ["D", at, y];
  if (
    r.goal === "unique classical solution" &&
    r.spatialInterval === undefined &&
    r.boundary === undefined
  ) {
    if (
      Object.keys(source).some(
        (k) => !["command", "recipe", "domains", "premises"].includes(k),
      ) ||
      ("command" in source && source.command !== null) ||
      ("premises" in source && !same(source.premises, []))
    )
      return;
    const second: Formula[] = [
      ["D", dx, x],
      ["D", dy, y],
    ];
    const lhs = linear(r.equation[1], second),
      rhs = linear(r.equation[2], second);
    if (!lhs || !rhs) return;
    const [xx, tt, constant] = lhs.map((q, i) => minus(q, rhs[i]));
    if (!tt[0] || constant[0]) return;
    return polynomialWave(x, y, r.initialTime, r.initial, div(neg(xx), tt));
  }
  const atoms: Formula[] = [dx, dy, ["D", dx, x]];
  const l = linear(r.equation[1], atoms),
    right = linear(r.equation[2], atoms);
  if (!l || !right) return;
  const op = l.map((a, i) => minus(a, right[i]));
  try {
    return transport(r, op) ?? heat(r, op);
  } catch (error) {
    if (error instanceof RangeError) return;
    throw error;
  }
}
