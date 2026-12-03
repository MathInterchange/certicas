import {
  coefficientX,
  differentiateX,
  expand,
  polynomialFormula,
  polynomialPrimitive,
} from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

function node(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === h && f.length === n + 1;
}
const eq = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);
const op = (name: string, a: Formula, b: Formula): Formula => [name, a, b];
const mul = (a: Formula, b: Formula) => op("Multiply", a, b);
const add = (a: Formula, b: Formula) => op("Add", a, b);
const div = (a: Formula, b: Formula) => op("Divide", a, b);
// log(u²)/2 is real on either side of a pole and locally analytic away from it.
const logAbs = (a: Formula): Formula => div(["Ln", op("Power", a, 2)], 2);
const split = (v: Formula, t: Formula, f: Formula): Formula => [
  "Which",
  ["Equal", v, 0],
  t,
  "True",
  f,
];
function cases(f: Formula, condition: Formula) {
  if (node(f, "Which", 4) && eq(f[1], condition) && f[3] === "True")
    return [f[2], f[4]] as const;
}
function fraction(input: Formula): [Formula, Formula] | undefined {
  if (node(input, "Divide", 2)) return [input[1], input[2]];
  if (node(input, "Power", 2) && input[2] === -1) return [1, input[1]];
  if (node(input, "Multiply", 2)) {
    for (const [n, d] of [
      [input[1], input[2]],
      [input[2], input[1]],
    ])
      if (node(d, "Power", 2) && d[2] === -1) return [n, d[1]];
  }
}
// P/Q with degrees at most two. The zero-polynomial denominator has an
// empty domain. Its excluded points stay bound to the original request.
export function parametricRational(
  input: Formula,
  parameters: readonly string[],
  allowAffine = false,
) {
  if (!parameters.length) return;
  const parts = fraction(input);
  if (!parts) return;
  const [numerator, denominator] = parts,
    ring = new SparseRing(["x", ...parameters], "lex");
  const p = expand(ring, numerator),
    q = expand(ring, denominator);
  if (
    !p ||
    !q ||
    !q.terms.some(([e]) => e[0] === 2 || (allowAffine && e[0] === 1)) ||
    [p, q].some((z) => z.terms.some(([e]) => e[0] > 2))
  )
    return;
  const [c, b, a] = [0, 1, 2].map((i) => coefficientX(q, i)),
    [w, v, u] = [0, 1, 2].map((i) => coefficientX(p, i));
  const twice = (z: SparsePolynomial) => z.scale([2n, 1n]);
  const delta = a.mul(c).scale([4n, 1n]).sub(b.pow(2)),
    h = differentiateX(q);
  const [A, B, H, D] = [a, b, h, delta].map((z) => polynomialFormula(z));
  if (A === undefined || B === undefined || H === undefined || D === undefined)
    return;
  const log = logAbs(denominator),
    positive = op("Equal", D, ["Abs", D]);
  const root: Formula = ["Sqrt", D],
    realRoot: Formula = ["Sqrt", ["Negate", D]];
  const linearFactorRatio = div(op("Subtract", H, realRoot), add(H, realRoot));
  const reciprocal = split(D, div(-2, H), [
    "Which",
    positive,
    div(mul(2, ["Arctan", div(H, root)]), root),
    "True",
    div(logAbs(linearFactorRatio), realRoot),
  ]);
  const scales = [op("Power", B, 3), mul(2, op("Power", A, 2))];
  function value(): Formula | undefined {
    const v1 = b.mul(v).sub(u.mul(c)),
      v2 = a.mul(v).sub(u.mul(b));
    const [l1, l2, l3, z1, z2, z3] = [
      u.mul(b.pow(2)),
      b.mul(v1),
      b.pow(2).mul(w).sub(v1.mul(c)),
      twice(a.mul(u)),
      v2,
      twice(a.pow(2).mul(w))
        .sub(twice(a.mul(u).mul(c)))
        .sub(v2.mul(b)),
    ].map((z) => polynomialFormula(z));
    const primitive = polynomialPrimitive(numerator, parameters)?.value();
    if (
      primitive === undefined ||
      l1 === undefined ||
      l2 === undefined ||
      l3 === undefined ||
      z1 === undefined ||
      z2 === undefined ||
      z3 === undefined
    )
      return;
    const affine = div(
      add(
        add(mul(l1, div(op("Power", "x", 2), 2)), mul(l2, "x")),
        mul(l3, log),
      ),
      scales[0],
    );
    const quadratic = div(
      add(add(mul(z1, "x"), mul(z2, log)), mul(z3, reciprocal)),
      scales[1],
    );
    return split(A!, split(B!, div(primitive, denominator), affine), quadratic);
  }
  function checkCoefficients(f: Formula, isQuadratic: boolean) {
    if (
      !node(f, "Divide", 2) ||
      !eq(f[2], scales[Number(isQuadratic)]) ||
      !node(f[1], "Add", 2) ||
      !node(f[1][1], "Add", 2)
    )
      return false;
    const terms = [f[1][1][1], f[1][1][2], f[1][2]];
    const basis = isQuadratic
      ? ["x", log, reciprocal]
      : [div(op("Power", "x", 2), 2), "x", log];
    const polys: SparsePolynomial[] = [];
    for (const [i, t] of terms.entries()) {
      if (!node(t, "Multiply", 2) || !eq(t[2], basis[i])) return false;
      const poly = expand(ring, t[1]);
      if (!poly || poly.terms.some(([e]) => e[0] !== 0)) return false;
      polys.push(poly);
    }
    const [U, V, W] = polys,
      x = ring.generator("x");
    if (isQuadratic)
      return U.mul(q!)
        .add(V.mul(h))
        .add(W)
        .equals(twice(a.pow(2)).mul(p!));
    return U.mul(x)
      .add(V)
      .mul(b.mul(x).add(c))
      .add(W.mul(b))
      .equals(b.pow(3).mul(p!));
  }
  function assess(candidate: Formula): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason:
        "An original-domain rational derivative or a coefficient branch remains open.",
      open: [id],
    });
    const outer = cases(candidate, op("Equal", A!, 0));
    if (!outer) return open("quadratic_coefficient_zero");
    const linear = cases(outer[0], op("Equal", B!, 0));
    if (
      !linear ||
      !node(linear[0], "Divide", 2) ||
      !eq(linear[0][2], denominator)
    )
      return open("constant_denominator_branch");
    const num = expand(ring, linear[0][1]);
    if (!num || !differentiateX(num).equals(p!))
      return open("constant_denominator_derivative");
    if (
      !checkCoefficients(linear[1], false) ||
      !checkCoefficients(outer[1], true)
    )
      return open("cleared_numerator_coefficients");
    // h^2 + delta = 4 a Q. For delta=0, h cannot vanish on this
    // domain; for delta<0 neither h +/- sqrt(-delta) can vanish.
    if (
      !h
        .pow(2)
        .add(delta)
        .equals(a.mul(q!).scale([4n, 1n]))
    )
      return open("quadratic_discriminant_identity");
    return {
      status: "proven",
      used: ["nonzero-denominator"],
      reason:
        "The constant, affine and quadratic denominator branches exhaust the real coefficient assignments. The logarithmic, repeated-root and arctangent derivatives give the reciprocal on each component. Clearing the nonzero denominator recovers the original numerator coefficient by coefficient.",
      artifact: {
        identity: "(Q')^2 + (4 a c - b^2) = 4 a Q",
        discriminantComplement: D,
        constants: "one independent constant on each component",
      },
    };
  }
  return {
    value,
    assess,
    denominator,
    method: "split the real quadratic denominator by degree and discriminant",
  };
}
