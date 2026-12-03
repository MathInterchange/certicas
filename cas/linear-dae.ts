import { SparseRing, nonzeroPoint, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  format,
  plus,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const inverse = ([n, d]: Rational) => rational(d, n);
const negative = ([n, d]: Rational): Rational => [-n, d];
const constant = (v: unknown) => scalar(translate(v));
function entries(raw: unknown, n: number) {
  if (!Array.isArray(raw) || raw.length !== n) return;
  const row = raw.map(constant);
  if (row.every((q): q is Rational => q !== undefined)) return row;
}
function matrix(raw: unknown) {
  if (!Array.isArray(raw) || raw.length !== 2) return;
  const rows = raw.map((r) => entries(r, 2));
  if (rows.every((r): r is Rational[] => r !== undefined)) return rows;
}
function at(p: SparsePolynomial, [n, d]: Rational) {
  return p.terms.reduce(
    (s, [[k], c]) =>
      plus(s, times(c, rational(n ** BigInt(k), d ** BigInt(k)))),
    zero,
  );
}
// Descriptor IVP E y' = A y + q(t), with one differentiated state and an
// algebraic constraint that fixes that state directly.
export function linearDae(source: Record<string, unknown>) {
  if (
    source.command !== null ||
    Object.keys(source).some(
      (k) => !["command", "recipe", "domains", "premises"].includes(k),
    )
  )
    return;
  const r = source.recipe as Record<string, unknown> | undefined;
  if (
    r?.kind !== "linear_dae_ivp" ||
    Object.keys(r).some(
      (k) =>
        ![
          "kind",
          "variable",
          "components",
          "mass",
          "matrix",
          "forcing",
          "initialTime",
          "initial",
        ].includes(k),
    )
  )
    return;
  const t = r.variable,
    names = r.components;
  if (
    typeof t !== "string" ||
    !Array.isArray(names) ||
    names.length !== 2 ||
    [t, ...names].some(
      (n) => typeof n !== "string" || !/^[a-z][a-z0-9]*$/.test(n),
    ) ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.domains !== undefined &&
      (!source.domains ||
        typeof source.domains !== "object" ||
        Array.isArray(source.domains) ||
        Object.entries(source.domains).some(
          ([k, v]) => k !== t || v !== "real",
        ))) ||
    new Set([t, ...names]).size !== 3
  )
    return;
  const E = matrix(r.mass),
    A = matrix(r.matrix),
    data = entries(r.initial, 2),
    t0 = constant(r.initialTime);
  if (
    !E ||
    !A ||
    !data ||
    !t0 ||
    !Array.isArray(r.forcing) ||
    r.forcing.length !== 2
  )
    return;
  const [[e, u], [v, w]] = E,
    [[a, b], [c, d]] = A;
  if (!e[0] || u[0] || v[0] || w[0] || !b[0] || !c[0] || d[0]) return;
  const ring = new SparseRing([t], "lex"),
    read = (f: unknown) => expand(ring, translate(f));
  const [f, g] = r.forcing.map(read);
  if (!f || !g) return;
  const x = g.scale(negative(inverse(c))),
    dx = differentiateX(x);
  const z = dx.scale(e).sub(x.scale(a)).sub(f).scale(inverse(b));
  const p = polynomialFormula(x),
    q = polynomialFormula(z);
  if (p === undefined || q === undefined) return;
  const expected = [at(x, t0), at(z, t0)];
  const consistent = expected.every((v, i) => format(v) === format(data[i]));
  const value = consistent ? ["Set", ["Tuple", p, q]] : "EmptySet";
  const artifact = {
    variable: t,
    componentOrder: names,
    pencilDeterminant: format(negative(times(b, c))),
    inverseATimesE: [
      ["0", "0"],
      [format(times(e, inverse(b))), "0"],
    ],
    nilpotencyIndex: 2,
    differentiationIndex: 2,
    reduction: [
      { component: names[0], value: p, from: "algebraic_row" },
      {
        component: names[1],
        value: q,
        from: "differentiate_constraint_and_substitute_in_differential_row",
      },
    ],
    consistentInitialState: expected.map(format),
    initialChecks: data.map((v, i) => format(v) === format(expected[i])),
  };
  const initialPoint = {
    [t]: { numerator: String(t0[0]), denominator: String(t0[1]) },
  };
  function assess(candidate: unknown): Verdict {
    const h = translate(candidate);
    if (
      h === "EmptySet" ||
      (Array.isArray(h) && h.length === 1 && h[0] === "Set")
    )
      return consistent
        ? {
            status: "refuted",
            reason:
              "The polynomial trajectory forced by the equations satisfies both initial data.",
            point: initialPoint,
            artifact,
          }
        : {
            status: "proven",
            reason:
              "The algebraic row fixes the first state and its differentiated constraint fixes the second. The prescribed initial state disagrees with that unique trajectory.",
            artifact,
          };
    if (
      !Array.isArray(h) ||
      h[0] !== "Set" ||
      h.length !== 2 ||
      !Array.isArray(h[1]) ||
      h[1][0] !== "Tuple" ||
      h[1].length !== 3
    )
      return {
        status: "unchecked",
        reason:
          "Expected a singleton pair of trajectories or an empty solution set.",
        open: ["complete_trajectory_set"],
      };
    const X = read(h[1][1]),
      Z = read(h[1][2]);
    if (!X || !Z)
      return {
        status: "unchecked",
        reason:
          "Polynomial residuals and regularity remain open for the submitted trajectory.",
        open: ["dae_residual_and_regularity"],
      };
    const residuals = [
      differentiateX(X).scale(e).sub(X.scale(a)).sub(Z.scale(b)).sub(f!),
      X.scale(c).add(g!),
    ];
    for (const [i, res] of residuals.entries())
      if (res.terms.length)
        return {
          status: "refuted",
          reason:
            "A row of the original descriptor system has a nonzero polynomial residual.",
          point: nonzeroPoint(res),
          artifact: { ...artifact, row: i + 1, residual: res.toJSON() },
        };
    if (!consistent)
      return {
        status: "refuted",
        reason:
          "The submitted trajectory solves the equations but violates a prescribed initial value.",
        point: initialPoint,
        artifact,
      };
    return {
      status: "proven",
      reason:
        "Both original descriptor rows vanish identically and the polynomial trajectory satisfies each initial datum. The algebraic row fixes the first state; differentiation and the nonzero coupling uniquely determine the second. The regular pencil has an invertible A and a nonzero square-zero A⁻¹E, proving differentiation index two.",
      artifact: {
        ...artifact,
        residuals: [0, 0],
        regularity: "polynomial on R",
      },
    };
  }
  return { value, assess, domains: { [t]: "real" } };
}
