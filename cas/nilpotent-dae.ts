import { SparseRing, nonzeroPoint, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import { solveRationalColumns } from "./rational-elimination.ts";
import {
  format,
  one,
  zero,
  plus,
  times,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

type Matrix = Rational[][];
function matrix(v: unknown, n: number): Matrix | undefined {
  if (!Array.isArray(v) || v.length !== n) return;
  const rows: Matrix = [];
  for (const raw of v) {
    if (!Array.isArray(raw) || raw.length !== n) return;
    const row: Rational[] = [];
    for (const f of raw) {
      const q = scalar(translate(f));
      if (!q) return;
      row.push(q);
    }
    rows.push(row);
  }
  return rows;
}
const transpose = (m: Matrix) => m[0].map((_, i) => m.map((r) => r[i]));
const dot = (a: Rational[], b: Rational[]) =>
  a.reduce((s, c, i) => plus(s, times(c, b[i])), zero);
function timesMatrix(a: Matrix, b: Matrix) {
  const cols = transpose(b);
  return a.map((r) => cols.map((c) => dot(r, c)));
}
function apply(m: Matrix, v: SparsePolynomial[]) {
  return m.map((row) =>
    row.reduce((p, c, i) => p.add(v[i].scale(c)), v[0].ring.constant(0)),
  );
}
function at(p: SparsePolynomial, [n, d]: Rational) {
  return p.terms.reduce(
    (s, [[k], c]) =>
      plus(s, times(c, rational(n ** BigInt(k), d ** BigInt(k)))),
    zero,
  );
}
const arr = (v: unknown, n: number): v is unknown[] =>
  Array.isArray(v) && v.length === n;
// The regular, purely algebraic descriptor block Ny' = y+h, N nilpotent.
export function nilpotentDae(source: Record<string, unknown>) {
  if (
    source.command !== null ||
    Object.keys(source).some(
      (k) => !["command", "recipe", "domains", "premises"].includes(k),
    )
  )
    return;
  const r = source.recipe as Record<string, unknown> | undefined;
  if (
    !r ||
    r.kind !== "linear_dae_ivp" ||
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
  const names = r.components,
    t = r.variable;
  if (
    typeof t !== "string" ||
    !Array.isArray(names) ||
    names.length < 2 ||
    names.length > 6 ||
    ![t, ...names].every(
      (v) => typeof v === "string" && /^[a-z][a-z0-9]*$/.test(v),
    ) ||
    new Set([t, ...names]).size !== names.length + 1 ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.domains !== undefined &&
      JSON.stringify(source.domains) !== "{}" &&
      JSON.stringify(source.domains) !== JSON.stringify({ [t]: "real" }))
  )
    return;
  const n = names.length,
    E = matrix(r.mass, n),
    A = matrix(r.matrix, n),
    t0 = scalar(translate(r.initialTime));
  if (!E || !A || !t0 || !arr(r.forcing, n) || !arr(r.initial, n)) return;
  const ring = new SparseRing([t], "lex"),
    read = (f: unknown) => expand(ring, translate(f));
  const forcing = r.forcing.map(read),
    initial = r.initial.map((f) => scalar(translate(f)));
  if (
    !forcing.every((v): v is SparsePolynomial => v !== undefined) ||
    !initial.every((v): v is Rational => v !== undefined)
  )
    return;
  const I = A.map((row, i) => row.map((_, j) => (i === j ? one : zero)));
  const cols = solveRationalColumns(
    A.map((row, i) => [...row, ...I[i]]),
    n,
  );
  if (!cols) return;
  const inverse = transpose(cols),
    N = timesMatrix(inverse, E);
  // Verify A inverse independently before reducing the differential system.
  const identity = timesMatrix(A, inverse);
  if (
    !identity.every((row, i) =>
      row.every((c, j) => format(c) === format(I[i][j])),
    )
  )
    return;
  const h = apply(inverse, forcing),
    reduction = [],
    powers = [I];
  let jets = h,
    sol = h.map(() => ring.constant(0));
  for (let k = 0; k < n; k++) {
    const contribution = apply(powers[k], jets);
    reduction.push({
      derivativeOrder: k,
      power: powers[k].map((row) => row.map(format)),
      term: contribution.map((p) => p.toJSON()),
    });
    sol = sol.map((p, j) => p.sub(contribution[j]));
    const next = timesMatrix(powers[k], N);
    if (next.every((row) => row.every((c) => !c[0]))) break;
    if (k === n - 1) return;
    powers.push(next);
    jets = jets.map(differentiateX);
  }
  const expressions = sol.map((p) => polynomialFormula(p));
  if (expressions.some((v) => v === undefined)) return;
  const initialChecks = sol.map(
      (p, i) => format(at(p, t0)) === format(initial[i]),
    ),
    consistent = initialChecks.every(Boolean);
  const point = {
    [t]: { numerator: String(t0[0]), denominator: String(t0[1]) },
  };
  const artifact = {
    componentOrder: names,
    differentiationIndex: powers.length,
    inverseATimesE: N.map((row) => row.map(format)),
    invertibleA: inverse.map((row) => row.map(format)),
    reduction,
    initialChecks,
    consistentInitialState: sol.map((p) => format(at(p, t0))),
  };
  const value = consistent ? ["Set", ["Tuple", ...expressions]] : "EmptySet";
  function assess(raw: unknown): Verdict {
    const f = translate(raw);
    if (
      f === "EmptySet" ||
      (Array.isArray(f) && f[0] === "Set" && f.length === 1)
    )
      return consistent
        ? {
            status: "refuted",
            reason:
              "The unique polynomial trajectory satisfies all initial data.",
            point,
            artifact,
          }
        : {
            status: "proven",
            reason:
              "Nilpotency determines the unique trajectory from the forcing. Its initial state violates at least one prescribed component.",
            artifact,
          };
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The trajectory and its regularity still need verification on the full real line.",
      open: ["descriptor_trajectory_and_data"],
    };
    if (
      !Array.isArray(f) ||
      f[0] !== "Set" ||
      f.length !== 2 ||
      !Array.isArray(f[1]) ||
      f[1][0] !== "Tuple" ||
      f[1].length !== n + 1
    )
      return open;
    const v = f[1].slice(1).map(read);
    if (
      !v.every(
        (q: SparsePolynomial | undefined): q is SparsePolynomial =>
          q !== undefined,
      )
    )
      return open;
    const lhs = apply(E!, v.map(differentiateX)),
      rhs = apply(A!, v);
    for (const [j, l] of lhs.entries()) {
      const residual = l.sub(rhs[j]).sub(forcing[j]!);
      if (residual.terms.length)
        return {
          status: "refuted",
          reason:
            "An original descriptor row has a nonzero polynomial residual at the supplied time.",
          point: nonzeroPoint(residual),
          artifact: { ...artifact, row: j + 1, residual: residual.toJSON() },
        };
    }
    if (!consistent)
      return {
        status: "refuted",
        reason: "The trajectory violates the prescribed initial state.",
        point,
        artifact,
      };
    return {
      status: "proven",
      reason:
        "All original rows vanish and all initial components match. From N^k=0, successive constraints determine N^(k−1)y through y uniquely by differentiating only the already determined smooth terms. The invertible A and nilpotent block certify a regular pencil and the stated differentiation index.",
      artifact: {
        ...artifact,
        residuals: lhs.map(() => 0),
        regularity: "polynomial on R",
      },
    };
  }
  return { value, assess, domains: { [t]: "real" } };
}
