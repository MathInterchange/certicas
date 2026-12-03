import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  differentiateAxis,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { solveRationalColumns } from "./rational-elimination.ts";
import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  format,
  plus,
  times,
  rational,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const minus = (a: Rational, b: Rational) => plus(a, [-b[0], b[1]]);
const pow = ([a, b]: Rational, n: number): Rational => [
  a ** BigInt(n),
  b ** BigInt(n),
];
const coordinate = ([n, d]: Rational) => ({
  numerator: String(n),
  denominator: String(d),
});
function restrict(p: SparsePolynomial, axis: number, q: Rational) {
  return new SparsePolynomial(
    p.ring,
    p.terms.map(([e, c]) => [
      e.map((n, j) => (j === axis ? 0 : n)),
      times(c, pow(q, e[axis])),
    ]),
  );
}
const laplacian = (p: SparsePolynomial) =>
  differentiateAxis(differentiateAxis(p, 0), 0).add(
    differentiateAxis(differentiateAxis(p, 1), 1),
  );
function degree(p: SparsePolynomial) {
  return Math.max(0, ...p.terms.map(([e]) => e[0] + e[1]));
}
type Side = { axis: number; coordinate: Rational; data: SparsePolynomial };
function boundaryProblem(
  source: Record<string, unknown>,
  r: Record<string, unknown>,
) {
  if (
    source.command !== null ||
    Object.keys(source).some(
      (k) => !["command", "recipe", "domains", "premises"].includes(k),
    ) ||
    (source.premises !== undefined && !same(source.premises, [])) ||
    Object.keys(r).some(
      (k) =>
        ![
          "kind",
          "variables",
          "dependent",
          "equation",
          "goal",
          "spatialRectangle",
          "boundary",
        ].includes(k),
    ) ||
    r.goal !== "unique classical solution" ||
    r.kind !== "solve_pde" ||
    !Array.isArray(r.variables) ||
    r.variables.length !== 2
  )
    return;
  const xs: string[] = r.variables,
    u = r.dependent;
  if (
    typeof u !== "string" ||
    ![u, ...xs].every(
      (v) => typeof v === "string" && /^[a-z][a-z0-9]*$/.test(v),
    ) ||
    new Set([u, ...xs]).size !== 3
  )
    return;
  if (
    source.domains !== undefined &&
    (!source.domains ||
      typeof source.domains !== "object" ||
      Array.isArray(source.domains) ||
      Object.entries(source.domains).some(
        ([k, v]) => !xs.includes(k) || v !== "real",
      ))
  )
    return;
  const [x, y] = xs,
    at = [u, x, y],
    L = ["Add", ["D", ["D", at, x], x], ["D", ["D", at, y], y]];
  const eq = r.equation;
  if (
    !Array.isArray(eq) ||
    eq.length !== 3 ||
    eq[0] !== "Equal" ||
    !same(eq[1], L)
  )
    return;
  const ring = new SparseRing(xs, "lex"),
    read = (f: unknown) => expand(ring, translate(f)),
    forcing = read(eq[2]);
  if (!forcing) return;
  const box = r.spatialRectangle;
  if (!Array.isArray(box) || box.length !== 2) return;
  const bounds: Rational[][] = [];
  for (const raw of box) {
    if (!Array.isArray(raw) || raw.length !== 2) return;
    const a = scalar(translate(raw[0])),
      b = scalar(translate(raw[1]));
    if (!a || !b || minus(b, a)[0] <= 0n) return;
    bounds.push([a, b]);
  }
  if (!Array.isArray(r.boundary) || r.boundary.length !== 4) return;
  const sides: Side[] = [];
  for (let axis = 0; axis < 2; axis++)
    for (const q of bounds[axis]) {
      const edge = r.boundary.find((v) => {
        if (
          !Array.isArray(v) ||
          v.length !== 3 ||
          v[0] !== "Equal" ||
          !Array.isArray(v[1]) ||
          v[1].length !== 3 ||
          v[1][0] !== u ||
          v[1][2 - axis] !== xs[1 - axis]
        )
          return false;
        const c = scalar(translate(v[1][1 + axis]));
        return c && format(q) === format(c);
      });
      if (!edge) return;
      const data = read(edge[2]);
      if (!data || data.terms.some(([e]) => e[axis])) return;
      sides.push({ axis, coordinate: q, data });
    }
  return { forcing, sides, bounds, ring, read };
}
function solve(forcing: SparsePolynomial, sides: Side[]) {
  const ring = forcing.ring,
    d = Math.max(degree(forcing) + 2, ...sides.map((s) => degree(s.data) + 1));
  if (d > 8) return;
  const basis: SparsePolynomial[] = [];
  for (let i = 0; i <= d; i++)
    for (let j = 0; j <= d - i; j++) basis.push(ring.fromTerms([[[i, j], 1]]));
  const apply = (p: SparsePolynomial) => [
    laplacian(p),
    ...sides.map((s) => restrict(p, s.axis, s.coordinate)),
  ];
  const columns = basis.map(apply),
    target = [forcing, ...sides.map((s) => s.data)];
  // Gather the coefficient equations A v = b. Uniqueness of homogeneous
  // Dirichlet data makes A injective on the polynomial search space.
  const rows = new Map<string, Rational[]>(),
    size = basis.length;
  [...columns, target].forEach((operators, col) =>
    operators.forEach((p, k) =>
      p.terms.forEach(([e, c]) => {
        const key = k + "/" + e.join(",");
        let row = rows.get(key);
        if (!row) {
          row = Array(size + 1).fill(zero);
          rows.set(key, row);
        }
        row[col] = c;
      }),
    ),
  );
  const normal = Array.from({ length: size }, () =>
    Array<Rational>(size + 1).fill(zero),
  );
  for (const row of rows.values())
    for (let i = 0; i < size; i++)
      if (row[i][0])
        for (let j = 0; j <= size; j++)
          if (row[j][0])
            normal[i][j] = plus(normal[i][j], times(row[i], row[j]));
  const solution = solveRationalColumns(normal, size)?.[0];
  if (!solution) return;
  const p = basis.reduce(
    (s, b, i) => s.add(b.scale(solution[i])),
    ring.constant(0),
  );
  if (apply(p).every((v, k) => v.equals(target[k])))
    return polynomialFormula(p);
}
export function rectanglePoisson(
  source: Record<string, unknown>,
  r: Record<string, unknown>,
) {
  const data = boundaryProblem(source, r);
  if (!data) return;
  const { forcing, sides, bounds, read, ring } = data;
  const value = solve(forcing, sides);
  if (value === undefined) return;
  function residuals(p: SparsePolynomial) {
    return [
      laplacian(p).sub(forcing),
      ...sides.map((s) => restrict(p, s.axis, s.coordinate).sub(s.data)),
    ];
  }
  function assess(raw: unknown): Verdict {
    const p = read(raw);
    if (!p)
      return {
        status: "unchecked",
        reason:
          "The candidate must have verified second derivatives and continuous boundary traces.",
        open: ["poisson_regularity_and_boundary_data"],
      };
    const rs = residuals(p),
      status = rs.map((q) => (q.terms.length ? "refuted" : "proven"));
    const artifact = {
      rectangle: bounds.map((b) => b.map(format)),
      interiorResidual: status[0],
      boundaryResiduals: status.slice(1),
      boundaryOrder: sides.map((s) => [
        ring.variables[s.axis],
        format(s.coordinate),
      ]),
      regularity: "polynomial on the closed rectangle",
    };
    const i = rs.findIndex((q) => q.terms.length);
    if (i < 0)
      return {
        status: "proven",
        reason:
          "The exact Laplacian and all four boundary traces agree. The difference of any two classical solutions is harmonic with zero boundary data, hence vanishes by the maximum principle.",
        artifact: { ...artifact, uniqueness: "maximum principle" },
      };
    // A nonzero bivariate polynomial cannot vanish on a product grid with
    // more points than its degree in either variable. Use interior points
    // on free axes and the specified endpoint on a constrained axis.
    const q = rs[i],
      s = i > 0 ? sides[i - 1] : undefined;
    const points = bounds.map(([a, b], j) => {
      if (s?.axis === j) return [s.coordinate];
      const n = Math.max(...q.terms.map(([e]) => e[j])) + 1;
      return Array.from({ length: n }, (_, k) =>
        plus(a, times(minus(b, a), rational(BigInt(k + 1), BigInt(n + 1)))),
      );
    });
    for (const a of points[0])
      for (const b of points[1])
        if (
          q.terms.reduce(
            (s, [[i, j], c]) => plus(s, times(c, times(pow(a, i), pow(b, j)))),
            zero,
          )[0]
        )
          return {
            status: "refuted",
            reason:
              "An exact rational point on the requested domain witnesses a nonzero equation or boundary residual.",
            point: {
              [ring.variables[0]]: coordinate(a),
              [ring.variables[1]]: coordinate(b),
            },
            artifact,
          };
    throw Error("No witness on the unisolvent grid");
  }
  return {
    value,
    assess,
    post(raw: unknown) {
      const p = read(raw);
      return p && residuals(p).map((q) => polynomialFormula(q));
    },
  };
}
