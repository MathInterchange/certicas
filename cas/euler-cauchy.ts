// For a repeated indicial root m, x=exp(t), y=x^m u(t) turns the
// Euler equation into A u''=P(t). On x>0 this change is bijective.
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  type Rational,
  times,
  plus,
  rational,
  zero,
  format,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const is = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v.length === n + 1 && v[0] === h;
const minus = (a: Rational, b: Rational) => plus(a, [-b[0], b[1]]);
function coeff(p: SparsePolynomial, e: number[]) {
  return p.terms.find(([v]) => v.every((n, i) => n === e[i]))?.[1] ?? zero;
}
export function eulerCauchyStudy(source: Record<string, unknown>) {
  if (!source || !is(source.command, "DSolve", 3)) return;
  const [, eqs, y, x] = source.command;
  if (
    typeof x !== "string" ||
    typeof y !== "string" ||
    x === y ||
    ![x, y].every((s) => /^[a-z][a-z0-9]*$/.test(s)) ||
    !is(eqs, "List", 1) ||
    !is(eqs[1], "Equal", 2)
  )
    return;
  const equation = eqs[1];
  if (
    Object.keys(source).some(
      (k) =>
        !["command", "equation", "initial", "domains", "premises"].includes(k),
    ) ||
    (source.equation !== undefined && !same(source.equation, equation)) ||
    (source.initial !== undefined && !same(source.initial, [])) ||
    (source.domains !== undefined &&
      !same(source.domains, {}) &&
      !same(source.domains, { [x]: "real" })) ||
    (source.premises !== undefined && !Array.isArray(source.premises))
  )
    return;
  const X: Formula = [y, x],
    dX: Formula = ["D", X, x],
    ddX: Formula = ["D", dX, x],
    logX: Formula = ["Ln", x];
  const jets = new SparseRing([x, "Y", "Dy", "DDy"], "lex"),
    ring = new SparseRing([x, "L", "C1", "C2"], "lex");
  const lhsAtoms = new Map([
    [JSON.stringify(x), x],
    [JSON.stringify(X), "Y"],
    [JSON.stringify(dX), "Dy"],
    [JSON.stringify(ddX), "DDy"],
  ]);
  const rhsAtoms = new Map([
    [JSON.stringify(x), x],
    [JSON.stringify(logX), "L"],
  ]);
  const lhs = expand(jets, renameAtoms(translate(equation[1]), lhsAtoms));
  const forcing = expand(ring, renameAtoms(translate(equation[2]), rhsAtoms));
  if (!lhs || !forcing) return;
  const A = coeff(lhs, [2, 0, 0, 1]),
    B = coeff(lhs, [1, 0, 1, 0]),
    C = coeff(lhs, [0, 1, 0, 0]);
  if (
    !A[0] ||
    lhs.terms.some(
      ([e]) =>
        ![
          [2, 0, 0, 1],
          [1, 0, 1, 0],
          [0, 1, 0, 0],
        ].some((v) => same(v, e)),
    )
  )
    return;
  const root = times(minus(A, B), rational(A[1], 2n * A[0]));
  if (
    root[1] !== 1n ||
    root[0] < 0n ||
    root[0] > 32n ||
    minus(C, times(A, times(root, root)))[0]
  )
    return;
  const m = Number(root[0]);
  if (forcing.terms.some(([[j, k]]) => j !== m || k > 24)) return;
  const hasLog = forcing.terms.some(([[, k]]) => k > 0);
  const premises = (source.premises ?? []) as Formula[],
    positive = premises.findIndex((p) => same(p, ["Greater", x, 0]));
  if (
    premises.some((p) => !same(p, ["Greater", x, 0])) ||
    (!hasLog && positive < 0)
  )
    return;
  const particular = ring.fromTerms(
    forcing.terms.map(([[j, k], c]) => [
      [j, k + 2, 0, 0],
      format(times(c, rational(A[1], A[0] * BigInt(k + 1) * BigInt(k + 2)))),
    ]),
  );
  const family = particular.add(
    ring.fromTerms([
      [[m, 0, 1, 0], 1],
      [[m, 1, 0, 1], 1],
    ]),
  );
  const view = new Map<string, Formula>([
    [JSON.stringify(x), x],
    ['"L"', logX],
    ['"C1"', "C1"],
    ['"C2"', "C2"],
  ]);
  function display(p: SparsePolynomial, sampled = false) {
    const expr = polynomialFormula(p);
    if (expr === undefined) return;
    const replacements = new Map(view);
    if (sampled) {
      replacements.set('"C1"', 1);
      replacements.set('"C2"', 1);
    }
    return renameAtoms(expr, replacements);
  }
  const value = display(family);
  if (value === undefined) return;
  const candidateAtoms = new Map(rhsAtoms);
  candidateAtoms.set('"C1"', "C1");
  candidateAtoms.set('"C2"', "C2");
  function analyze(v: Formula) {
    const q = expand(ring, renameAtoms(translate(v), candidateAtoms));
    if (!q) return;
    // Apply the original differential operator to each submitted monomial.
    const terms: [number[], string][] = [];
    for (const [[j, k, i, h], c] of q.terms) {
      const slope = BigInt(j - m);
      function term(degree: number, factor: bigint) {
        if (factor)
          terms.push([
            [j, degree, i, h],
            format(times(c, times(A, [factor, 1n]))),
          ]);
      }
      term(k, slope * slope);
      term(k - 1, 2n * slope * BigInt(k));
      term(k - 2, BigInt(k * (k - 1)));
    }
    const residual = ring.fromTerms(terms).sub(forcing!);
    const determinant = minus(
      times(coeff(q, [m, 0, 1, 0]), coeff(q, [m, 1, 0, 1])),
      times(coeff(q, [m, 0, 0, 1]), coeff(q, [m, 1, 1, 0])),
    );
    return {
      residual,
      determinant,
      affine: q.terms.every(([[, , i, h]]) => i + h <= 1),
    };
  }
  function assess(v: Formula): Verdict {
    const result = analyze(v),
      used = hasLog ? [] : ["premise-" + (positive + 1)];
    if (!result)
      return {
        status: "unchecked",
        reason:
          "The proposed solution lies outside the polynomial fragment in x, log(x) and the two constants.",
        open: ["equation_residual", "complete_solution_family"],
      };
    if (result.residual.terms.length) {
      const atOne = result.residual.terms.reduce(
        (s, [[, k, i, h], c]) => (k || i || h ? s : plus(s, c)),
        zero,
      );
      if (atOne[0] && premises.length === 0)
        return {
          status: "refuted",
          point: {
            [ring.variables[0]]: { numerator: "1", denominator: "1" },
            C1: { numerator: "0", denominator: "1" },
            C2: { numerator: "0", denominator: "1" },
          },
          reason:
            "Substitution at x=1 and both constants zero gives a nonzero exact residual.",
          artifact: { residual: format(atOne) },
        };
      return {
        status: "unchecked",
        reason: "Substitution leaves a nonzero formal residual.",
        open: ["differential_residual"],
      };
    }
    if (!result.affine || !result.determinant[0])
      return {
        status: "unchecked",
        used,
        reason:
          "The equation is satisfied. Coverage of both integration constants remains open.",
        open: ["complete_solution_family"],
      };
    return {
      status: "proven",
      used,
      reason:
        "Substitution annihilates the residual on x>0. The bijection t=log(x), u=y/x^m transforms the equation to a forced second derivative. Two integrations leave an affine function of t, and the submitted constants span both coefficients.",
      artifact: {
        domain: ["Greater", x, 0],
        domainSource: hasLog
          ? "real logarithm in the forcing"
          : "positive-variable premise",
        indicialRoot: m,
        leadingCoefficient: format(A),
        parameterDeterminant: format(result.determinant),
      },
    };
  }
  function post(v: Formula) {
    const q = analyze(v);
    if (!q) return;
    const residual = display(q.residual, true);
    if (residual !== undefined) return [residual];
  }
  return { value, assess, post };
}
