import { realOdeRequest } from "./real-ode-request.ts";
// y'' - (k²x²+k)y = P(x) exp(-kx²/2), k positive rational.
// The growing Gaussian and its reduction-of-order partner have Wronskian 1.
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  coefficientX,
  differentiateX as D,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { literal, type Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import {
  rational,
  times,
  plus,
  format,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const minus = (a: Rational, b: Rational) => plus(a, [-b[0], b[1]]);
const coeff = (p: SparsePolynomial, powers: number[]) =>
  p.terms.find(([v]) => same(v, powers))?.[1] ?? zero;

export function gaussianOde(source: Record<string, unknown>) {
  const request = realOdeRequest(source, true);
  if (!request) return;
  const { x, y, eq, initial } = request;
  const yx = [y, x],
    ddy = ["D", ["D", yx, x], x];
  let potentialTerm: Formula,
    forcing: Formula = 0;
  if (same(eq[1], ddy)) potentialTerm = eq[2];
  else if (node(eq[1], "Subtract", 2) && same(eq[1][1], ddy)) {
    potentialTerm = eq[1][2];
    forcing = translate(eq[2]);
  } else return;
  if (!node(potentialTerm, "Multiply", 2)) return;
  const potential = same(potentialTerm[1], yx)
    ? potentialTerm[2]
    : same(potentialTerm[2], yx)
      ? potentialTerm[1]
      : undefined;
  const X = new SparseRing([x], "lex"),
    Xvar = X.generator(x);
  const pot = potential !== undefined && expand(X, translate(potential));
  if (!pot || pot.terms.length !== 2) return;
  const k = coeff(pot, [0]),
    kValue = literal(k);
  if (
    k[0] <= 0n ||
    kValue === undefined ||
    format(coeff(pot, [2])) !== format(times(k, k))
  )
    return;
  const half: Formula = ["Divide", mul(kValue, ["Power", x, 2]), 2];
  const grow: Formula = ["Exp", half],
    decay: Formula = ["Exp", ["Negate", half]];
  const sqrtK: Formula = kValue === 1 ? 1 : ["Sqrt", kValue];
  const moment: Formula = [
    "Multiply",
    ["Divide", ["Sqrt", "Pi"], mul(2, sqrtK)],
    ["Erf", mul(sqrtK, x)],
  ];
  let P = X.constant(0);
  if (forcing !== 0) {
    if (!node(forcing, "Multiply", 2)) return;
    const factor = same(forcing[1], decay)
      ? forcing[2]
      : same(forcing[2], decay)
        ? forcing[1]
        : undefined;
    const p = factor !== undefined && expand(X, factor);
    if (!p || (p.terms[0]?.[0][0] ?? 0) > 64) return;
    P = p;
  }
  const data: Rational[] = [];
  for (const location of [
    [y, 0],
    ["Apply", ["Derivative", y, 1], 0],
  ]) {
    if (!initial.length) break;
    const datum = initial.find(
      (v) => node(v, "Equal", 2) && same(v[1], location),
    );
    if (!node(datum, "Equal", 2)) return;
    const c = expand(X, translate(datum[2]));
    if (!c || c.terms.some(([[j]]) => j !== 0)) return;
    data.push(coeff(c, [0]));
  }
  // L(exp(-kx²/2) Q) / exp(-kx²/2) = Q'' - 2kxQ' - 2kQ.
  // Its diagonal coefficient at degree j is -2k(j+1).
  const twiceK = times(k, [2n, 1n]);
  const minusOperator = (q: SparsePolynomial, variable: SparsePolynomial) =>
    D(D(q)).sub(variable.mul(D(q)).add(q).scale(twiceK));
  let rest = P,
    Q = X.constant(0);
  while (rest.terms.length) {
    const [[[j], c]] = rest.terms;
    const cj = times(c, rational(-k[1], 2n * k[0] * BigInt(j + 1)));
    const term = X.fromTerms([[[j], format(cj)]]);
    Q = Q.add(term);
    rest = rest.sub(minusOperator(term, Xvar));
  }
  const q = polynomialFormula(Q);
  const a = data.length ? literal(minus(data[0], coeff(Q, [0]))) : "C1";
  const b = data.length ? literal(minus(data[1], coeff(Q, [1]))) : "C2";
  if (q === undefined || a === undefined || b === undefined) return;
  const value = add(mul(grow, add(a, mul(b, moment))), mul(decay, q));
  const modes = new SparseRing([x, "C1", "C2", "G", "H", "S"], "lex");
  const base = new SparseRing([x, "C1", "C2"], "lex");
  const atoms = new Map([
    [JSON.stringify(grow), "G"],
    [JSON.stringify(decay), "H"],
    [JSON.stringify(moment), "S"],
    ...[x, "C1", "C2"].map((s): [string, string] => [JSON.stringify(s), s]),
  ]);
  const forcingPoly = base.fromTerms(
    P.terms.map(([[j], c]) => [[j, 0, 0], format(c)]),
  );
  function analyze(v: unknown) {
    const p = expand(modes, renameAtoms(translate(v), atoms));
    if (!p) return;
    // Read the actual submitted expression as grow*(A+B*S) + decay*C.
    let A = base.constant(0),
      B = base.constant(0),
      C = base.constant(0);
    for (const [[j, u, w, g, h, s], c] of p.terms) {
      const term = base.fromTerms([[[j, u, w], format(c)]]);
      if (g === 1 && h === 0 && s === 0) A = A.add(term);
      else if (g === 1 && h === 0 && s === 1) B = B.add(term);
      else if (g === 0 && h === 1 && s === 0) C = C.add(term);
      else return;
    }
    const variable = base.generator(x);
    const plusOperator = (v: SparsePolynomial) =>
      D(D(v)).add(variable.mul(D(v)).scale(twiceK));
    const residual = [
      plusOperator(A),
      plusOperator(B),
      minusOperator(C, variable)
        .add(D(B).scale([2n, 1n]))
        .sub(forcingPoly),
    ];
    const init = [
      coefficientX(A.add(C), 0),
      coefficientX(D(A).add(B).add(D(C)), 0),
    ];
    return { residual, init };
  }
  function assess(v: unknown): Verdict {
    const check = analyze(v);
    if (!check)
      return {
        status: "unchecked",
        open: ["gaussian_solution_form"],
        reason:
          "The submitted expression is outside the real Gaussian and error-function checker.",
      };
    const { residual, init } = check;
    const open: string[] = [];
    if (residual.some((p) => p.terms.length))
      open.push("differential_residual");
    const atZero = init.map((p) => coeff(p, [0, 0, 0]));
    const ad = times(coeff(init[0], [0, 1, 0]), coeff(init[1], [0, 0, 1]));
    const bc = times(coeff(init[0], [0, 0, 1]), coeff(init[1], [0, 1, 0]));
    const determinant = minus(ad, bc);
    if (data.length) {
      for (const [i, target] of data.entries())
        if (!init[i].equals(base.constant(format(target))))
          open.push(i === 0 ? "initial_value" : "initial_derivative");
    } else if (
      !determinant[0] ||
      init.some((p) => p.terms.some(([[, u, w]]) => u + w > 1))
    )
      open.push("complete_solution_family");
    const artifact = {
      domain: "real line",
      k: format(k),
      residual: residual.map((p) => p.toJSON().terms),
      initialMap: init.map((p) => p.toJSON().terms),
      initialData: data.map(format),
      wronskian: 1,
      ...(data.length ? {} : { initialMapDeterminant: format(determinant) }),
      momentDerivative: "exp(-k x²)",
      identity: "https://dlmf.nist.gov/7.2.E1",
    };
    if (
      data.some(
        (v, i) =>
          init[i].equals(base.constant(format(atZero[i]))) &&
          format(v) !== format(atZero[i]),
      )
    )
      return {
        status: "refuted",
        point: { [x]: { numerator: "0", denominator: "1" } },
        reason:
          "At the origin an initial value of the submitted candidate differs from the prescribed rational datum.",
        artifact,
      };
    if (open.length)
      return {
        status: "unchecked",
        open,
        reason:
          "The submitted expression leaves a residual, initial-data or completeness obligation open.",
        artifact,
      };
    return {
      status: "proven",
      reason: data.length
        ? "Substitution gives zero residual and both initial values match. The continuous coefficients on the real line give a unique global solution."
        : "Substitution gives zero residual. The invertible affine map of the two constants realizes every pair of initial data at zero. The coefficients are continuous on the real line, so this family contains every solution.",
      artifact,
    };
  }
  function post(v: unknown) {
    const result = analyze(v);
    if (!result) return;
    // The upstream residual samples set both arbitrary constants to one.
    const specialize = (p: SparsePolynomial) =>
      polynomialFormula(
        X.fromTerms(p.terms.map(([[j], c]) => [[j], format(c)])),
      );
    const [A, B, C] = result.residual.map(specialize);
    if (A === undefined || B === undefined || C === undefined) return;
    const values: Formula[] = [
      add(mul(grow, add(A, mul(B, moment))), mul(decay, C)),
    ];
    for (const [i, target] of data.entries()) {
      const diff = specialize(
        result.init[i].sub(base.constant(format(target))),
      );
      if (diff === undefined) return;
      values.push(diff);
    }
    return values;
  }
  return { value, assess, post };
}
