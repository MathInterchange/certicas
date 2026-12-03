// Finite Taylor jets of a planar center graph with a stable transverse direction.
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  coefficientX,
  differentiateX,
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { type Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  format,
  zero,
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function residual(
  h: SparsePolynomial,
  F: SparsePolynomial,
  G: SparsePolynomial,
  n: number,
) {
  const R = h.ring,
    X = R.generator("x"),
    cut = (p: SparsePolynomial) =>
      new SparsePolynomial(
        R,
        p.terms.filter(([[i]]) => i <= n),
      );
  function substitute(field: SparsePolynomial) {
    let sum = R.constant(0);
    for (const [[i, j], c] of field.terms) {
      if (i + 2 * j > n) continue; // Input h has zero constant and linear terms.
      let term = X.pow(i).scale(c);
      for (let k = 0; k < j; k++) term = cut(term.mul(h));
      sum = sum.add(term);
    }
    return sum;
  }
  return cut(differentiateX(h).mul(substitute(F))).sub(substitute(G));
}
function commandMatches(
  cmd: Formula,
  F: SparsePolynomial,
  G: SparsePolynomial,
  n: number,
) {
  if (
    !node(cmd, "Apply", 2) ||
    !node(cmd[1], "Function", 2) ||
    !node(cmd[2], "First", 1) ||
    !node(cmd[2][1], "Solve", 2)
  )
    return false;
  const [, eqs, vars] = cmd[2][1],
    w = cmd[1][2];
  if (
    !node(eqs, "List", n - 1) ||
    !node(vars, "List", n - 1) ||
    typeof w !== "string" ||
    w === "x"
  )
    return false;
  const names = vars.slice(1);
  if (
    !names.every(
      (v): v is string =>
        typeof v === "string" && /^[a-z][a-z0-9]*$/.test(v) && v !== "x",
    ) ||
    new Set(names).size !== names.length
  )
    return false;
  const R = new SparseRing(["x", ...names], "lex"),
    X = R.generator("x"),
    atoms = new Map<string, Formula>([[JSON.stringify("x"), "x"]]);
  let H = R.constant(0);
  for (const [i, v] of names.entries()) {
    H = H.add(R.generator(v).mul(X.pow(i + 2)));
    atoms.set(JSON.stringify(["At", w, i + 1]), v);
  }
  if (!expand(R, renameAtoms(cmd[1][1], atoms))?.equals(H)) return false;
  const wanted = residual(H, F, G, n);
  function lower(f: Formula): Formula | undefined {
    if (!Array.isArray(f)) return f;
    if (node(f, "D", 2) && f[2] === "x") {
      const p = expand(R, f[1]);
      return p && polynomialFormula(differentiateX(p));
    }
    const args: Formula[] = [];
    for (const a of f.slice(1)) {
      const v = lower(a);
      if (v === undefined) return;
      args.push(v);
    }
    return [f[0], ...args];
  }
  const orders = new Set<number>();
  for (const eq of eqs.slice(1)) {
    if (
      !node(eq, "Equal", 2) ||
      eq[2] !== 0 ||
      !node(eq[1], "ReplaceAll", 2) ||
      JSON.stringify(eq[1][2]) !== JSON.stringify(["Rule", "x", 0])
    )
      return false;
    const d = eq[1][1];
    if (
      typeof d !== "object" ||
      !Array.isArray(d) ||
      d[0] !== "D" ||
      !d.slice(2).every((v: Formula) => v === "x")
    )
      return false;
    const degree = d.length - 2;
    if (degree < 2 || degree > n) return false;
    const f = lower(d[1]),
      p = f !== undefined && expand(R, f);
    if (!p || !coefficientX(p, degree).equals(coefficientX(wanted, degree)))
      return false;
    orders.add(degree);
  }
  return orders.size === n - 1;
}
export function centerManifold(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "problem", "domains", "premises"].includes(k),
    ) ||
    (source.domains !== undefined &&
      JSON.stringify(source.domains) !== JSON.stringify({ x: "real" })) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const p = source.problem as Record<string, unknown> | undefined;
  if (
    !p ||
    p.operation !== "center_manifold" ||
    Object.keys(p).some(
      (k) =>
        !["operation", "rhs", "normalization", "throughDegree"].includes(k),
    ) ||
    p.normalization !== "h(0)=h'(0)=0" ||
    !Array.isArray(p.rhs) ||
    p.rhs.length !== 2
  )
    return;
  const order = p.throughDegree;
  if (
    typeof order !== "number" ||
    !Number.isInteger(order) ||
    order < 2 ||
    order > 8
  )
    return;
  const n: number = order;
  const plane = new SparseRing(["x", "y"], "lex"),
    F = expand(plane, translate(p.rhs[0])),
    G = expand(plane, translate(p.rhs[1]));
  if (!F || !G) return;
  const coeff = (v: SparsePolynomial, i: number, j: number): Rational =>
    v.terms.find(([[a, b]]) => a === i && j === b)?.[1] ?? zero;
  const transverse = coeff(G, 0, 1);
  if (
    transverse[0] >= 0n ||
    [F, G].some((p) => coeff(p, 0, 0)[0] || coeff(p, 1, 0)[0])
  )
    return;
  try {
    if (!commandMatches(translate(source.command), F, G, n)) return;
    const R = new SparseRing(["x"], "lex"),
      X = R.generator("x");
    let H = R.constant(0);
    for (let j = 2; j <= n; j++) {
      const r = coefficientX(residual(H, F, G, n), j).terms[0]?.[1] ?? zero;
      const c = times(r, rational(transverse[1], transverse[0]));
      H = H.add(X.pow(j).scale(c));
    }
    const value = polynomialFormula(H);
    if (value === undefined) return;
    function assess(raw: Formula): Verdict {
      const h = expand(R, translate(raw)),
        open = (name: string): Verdict => ({
          status: "unchecked",
          reason:
            "The proposed center graph leaves a Taylor coefficient or normalization open.",
          open: [name],
        });
      if (!h || h.terms.some(([[i]]) => i < 2 || i > n))
        return open("normalized_polynomial_through_order");
      const rem = residual(h, F!, G!, n);
      if (rem.terms.length)
        return {
          ...open("invariance_residual"),
          artifact: { firstNonzeroDegree: rem.terms.at(-1)![0][0] },
        };
      return {
        status: "proven",
        reason:
          "The linearization has one zero eigenvalue along the x axis and one strictly negative transverse eigenvalue. The normalized graph has invariance residual h′F(x,h)−G(x,h) zero through the requested order. At each degree the new coefficient has multiplier minus the transverse eigenvalue, so the normalized Taylor jet is unique.",
        artifact: {
          order: n,
          transverseEigenvalue: format(transverse),
          coefficientsFromDegreeTwo: Array.from({ length: n - 1 }, (_, i) =>
            format(coefficientX(h, i + 2).terms[0]?.[1] ?? zero),
          ),
          residualCoefficientsThroughOrder: Array.from(
            { length: n + 1 },
            (_, i) => format(coefficientX(rem, i).terms[0]?.[1] ?? zero),
          ),
          residualOrderAtLeast: n + 1,
        },
      };
    }
    return { value, assess, domains: { x: "real" } };
  } catch (e) {
    if (e instanceof RangeError) return;
    throw e;
  }
}
