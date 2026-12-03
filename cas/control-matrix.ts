import { riccatiRadicals } from "./riccati-radicals.ts";
import { scalar } from "./local-limits.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  zero,
  one,
  rational,
  plus,
  times,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const neg = ([n, d]: Rational): Rational => [-n, d];
const sub = (a: Rational, b: Rational) => plus(a, neg(b));
const ratio = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const dot = (a: Rational[], b: Rational[]) =>
  a.reduce((s, v, i) => plus(s, times(v, b[i])), zero);
const open = (name: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted matrix leaves a symmetry, residual or selection condition open.",
  open: [name],
});
const matrix = (a: Formula, b: Formula, c: Formula): Formula => [
  "List",
  ["List", a, b],
  ["List", b, c],
];
function matrixEntries(f: Formula) {
  if (node(f, "List", 2) && node(f[1], "List", 2) && node(f[2], "List", 2))
    return [f[1][1], f[1][2], f[2][1], f[2][2]];
}
function rationalMatrix(v: unknown, n: number, m: number) {
  if (
    !Array.isArray(v) ||
    v.length !== n ||
    !v.every((row) => Array.isArray(row) && row.length === m)
  )
    return;
  const entries = v.flat().map((q) => scalar(translate(q)));
  if (entries.every((q): q is Rational => q !== undefined)) return entries;
}
function matrixSolve(cmd: Formula, positive: boolean) {
  if (
    !node(cmd, "Apply", 2) ||
    !node(cmd[1], "Function", 2) ||
    !node(cmd[2], "First", 1)
  )
    return;
  const [, body, w] = cmd[1];
  if (typeof w !== "string" || !/^[a-z][a-z0-9]*$/.test(w)) return;
  const at = (i: number): Formula => ["At", w, i];
  if (!same(body, matrix(at(1), at(2), at(3)))) return;
  let solve = cmd[2][1];
  if (positive) {
    if (!node(solve, "Filter", 2) || !node(solve[2], "Function", 2)) return;
    const [, test, binder] = solve[2];
    if (typeof binder !== "string" || !/^[a-z][a-z0-9]*$/.test(binder)) return;
    const elem = (i: number): Formula => ["At", binder, i];
    const guard = [
      "And",
      ["Greater", elem(1), 0],
      [
        "Greater",
        ["Subtract", ["Multiply", elem(1), elem(3)], ["Power", elem(2), 2]],
        0,
      ],
    ];
    if (!same(test, guard)) return;
    solve = solve[1];
  }
  if (
    !node(solve, "Solve", 2) ||
    !node(solve[1], "List", 3) ||
    !node(solve[2], "List", 3)
  )
    return;
  const vars = solve[2].slice(1);
  if (
    !vars.every(
      (x): x is string => typeof x === "string" && /^[a-z][a-z0-9]*$/.test(x),
    ) ||
    new Set(vars).size !== 3
  )
    return;
  const ring = new SparseRing(vars, "lex"),
    eqs: SparsePolynomial[] = [];
  for (const eq of solve[1].slice(1)) {
    if (!node(eq, "Equal", 2)) return;
    const p = expand(ring, ["Subtract", eq[1], eq[2]]);
    if (!p) return;
    eqs.push(p);
  }
  return { ring, eqs };
}
function equationsMatch(
  expected: SparsePolynomial[],
  submitted: SparsePolynomial[],
) {
  const rows = [...submitted];
  for (const p of expected) {
    const i = rows.findIndex(
      (q) => q.equals(p) || q.equals(p.scale([-1n, 1n])),
    );
    if (i < 0) return false;
    rows.splice(i, 1);
  }
  return rows.length === 0;
}
const determinant2 = (a: Rational, b: Rational, c: Rational, d: Rational) =>
  sub(times(a, d), times(b, c));
function determinant3([a, b, c]: Rational[][]) {
  return dot(a, [
    determinant2(b[1], b[2], c[1], c[2]),
    neg(determinant2(b[0], b[2], c[0], c[2])),
    determinant2(b[0], b[1], c[0], c[1]),
  ]);
}
function lyapunov(problem: Record<string, unknown>, cmd: Formula) {
  if (
    problem.convention !== "transpose(A)*P+P*A=-Q" ||
    Object.keys(problem).some(
      (k) => !["operation", "A", "Q", "convention"].includes(k),
    )
  )
    return;
  const A = rationalMatrix(problem.A, 2, 2),
    Q = rationalMatrix(problem.Q, 2, 2),
    sys = matrixSolve(cmd, false);
  if (!sys || !A || !Q || sub(Q[1], Q[2])[0]) return;
  const [a, b, c, d] = A,
    two: Rational = [2n, 1n];
  // Coefficients in P11, P12, P22 of the three symmetric residuals.
  const rows = [
      [times(two, a), times(two, c), zero],
      [b, plus(a, d), c],
      [zero, times(two, b), times(two, d)],
    ],
    q = [Q[0], Q[1], Q[3]];
  const variables = sys.ring.variables.map((s) => sys.ring.generator(s));
  const eqs = rows.map((row, i) =>
    row.reduce(
      (p, k, j) => p.add(variables[j].scale(k)),
      sys.ring.constant(format(q[i])),
    ),
  );
  if (!equationsMatch(eqs, sys.eqs)) return;
  const det = determinant3(rows);
  if (!det[0]) return;
  const sol = variables.map((_, j) =>
    ratio(
      determinant3(
        rows.map((row, i) => row.map((v, k) => (k === j ? neg(q[i]) : v))),
      ),
      det,
    ),
  );
  const value = matrix(
    numberValue(sol[0]),
    numberValue(sol[1]),
    numberValue(sol[2]),
  );
  function assess(v: Formula): Verdict {
    const entries = matrixEntries(translate(v))?.map(scalar);
    if (
      !entries?.every((p): p is Rational => p !== undefined) ||
      sub(entries[1], entries[2])[0]
    )
      return open("symmetric_exact_matrix");
    const [p, t, , u] = entries,
      residual = Q!.map((base, index) => {
        const i = Math.floor(index / 2),
          j = index % 2;
        let v = base;
        for (let k = 0; k < 2; k++)
          v = plus(
            v,
            plus(
              times(A![2 * k + i], entries[2 * k + j]),
              times(entries[2 * i + k], A![2 * k + j]),
            ),
          );
        return v;
      });
    if (residual.some((r) => r[0]))
      return {
        ...open("lyapunov_residual"),
        artifact: { residual: residual.map(format) },
      };
    const minor = determinant2(p, t, t, u);
    return {
      status: "proven",
      reason:
        "The symmetric candidate satisfies all entries of AᵀP+PA+Q=0 in rational arithmetic. The nonzero determinant of the induced linear system proves uniqueness among symmetric matrices. Its leading principal minors determine positive definiteness.",
      artifact: {
        residual: residual.map(format),
        operatorDeterminant: format(det),
        leadingPrincipalMinors: [format(p), format(minor)],
        positiveDefinite: p[0] > 0n && minor[0] > 0n,
      },
    };
  }
  return { value, assess };
}
function riccati(problem: Record<string, unknown>, cmd: Formula) {
  if (
    problem.require !== "positive definite P" ||
    Object.keys(problem).some(
      (k) => !["operation", "A", "B", "Q", "R", "require"].includes(k),
    )
  )
    return;
  const A = rationalMatrix(problem.A, 2, 2),
    B = rationalMatrix(problem.B, 2, 1),
    Q = rationalMatrix(problem.Q, 2, 2),
    R = rationalMatrix(problem.R, 1, 1),
    sys = matrixSolve(cmd, true);
  if (
    !A ||
    !B ||
    !Q ||
    !R ||
    !sys ||
    A[0][0] ||
    A[2][0] ||
    A[3][0] ||
    !A[1][0] ||
    B[0][0] ||
    !B[1][0] ||
    R[0][0] <= 0n ||
    sub(Q[1], Q[2])[0] ||
    Q[0][0] <= 0n ||
    determinant2(Q[0], Q[1], Q[2], Q[3])[0] <= 0n
  )
    return;
  const h = A[1],
    g = ratio(times(B[1], B[1]), R[0]),
    sign: Rational = h[0] > 0n ? one : [-1n, 1n];
  const [p, t, u] = sys.ring.variables.map((s) => sys.ring.generator(s)),
    qq = Q.map((v) => sys.ring.constant(format(v)));
  const eqs = [
    qq[0].sub(t.mul(t).scale(g)),
    p.scale(h).add(qq[1]).sub(t.mul(u).scale(g)),
    t
      .scale(times([2n, 1n], h))
      .add(qq[3])
      .sub(u.mul(u).scale(g)),
  ];
  if (!equationsMatch(eqs, sys.eqs)) return;
  const tower = riccatiRadicals(
    ratio(Q[0], g),
    ratio(Q[3], g),
    ratio(times([2n, 1n], times(h, sign)), g),
  );
  const v: Formula = sign[0] < 0n ? ["Negate", tower.vValue] : tower.vValue;
  const c = numberValue(ratio(times(g, sign), h)),
    offset = numberValue(ratio(Q[1], h));
  const m = (a: Formula, b: Formula): Formula =>
    a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
  const base = m(c, m(tower.vValue, tower.wValue));
  const value = matrix(
    offset === 0 ? base : ["Subtract", base, offset],
    v,
    tower.wValue,
  );
  function assess(raw: Formula): Verdict {
    const entries = matrixEntries(translate(raw))?.map(tower.read);
    if (
      !entries?.every((p): p is SparsePolynomial => p !== undefined) ||
      !entries[1].equals(entries[2])
    )
      return open("symmetric_real_radical_matrix");
    const [p, t, , u] = entries;
    const residual = [
      tower.q(Q![0]).sub(tower.mul(t, t).scale(g)),
      p.scale(h).add(tower.q(Q![1])).sub(tower.mul(t, u).scale(g)),
      t
        .scale(times([2n, 1n], h))
        .add(tower.q(Q![3]))
        .sub(tower.mul(u, u).scale(g)),
    ];
    if (residual.some((f) => f.terms.length)) return open("riccati_residual");
    if (!u.equals(tower.W) || !t.equals(tower.V.scale(sign)))
      return open("positive_definite_stabilizing_branch");
    return {
      status: "proven",
      reason:
        "The three symmetric Riccati residuals vanish exactly. For the selected signs the closed-loop trace −g P22 is negative and determinant h g P12 is positive, hence the closed loop is Hurwitz. The Lyapunov identity with Q+PBR⁻¹BᵀP positive definite implies P>0. Conversely every positive solution makes the closed loop Hurwitz by the same identity; these signs uniquely determine P12, P22 and then P11.",
      artifact: {
        stateCoupling: format(h),
        inputWeight: format(g),
        costLeadingMinors: [
          format(Q![0]),
          format(determinant2(Q![0], Q![1], Q![2], Q![3])),
        ],
        residual: [0, 0, 0],
        closedLoop: { trace: "negative", determinant: "positive" },
        positiveDefinite: true,
        uniquePositiveSolution: true,
      },
    };
  }
  return { value, assess };
}
export function controlMatrix(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "problem", "domains", "premises"].includes(k),
    ) ||
    (source.domains !== undefined && !same(source.domains, {})) ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  const p = source.problem;
  if (!p || typeof p !== "object" || Array.isArray(p)) return;
  const problem = p as Record<string, unknown>;
  if (problem.operation === "continuous_algebraic_riccati")
    return riccati(problem, translate(source.command));
  if (problem.operation === "continuous_lyapunov")
    return lyapunov(problem, translate(source.command));
}
