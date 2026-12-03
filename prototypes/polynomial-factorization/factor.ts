import type { MathJsonExpression } from "@cortex-js/compute-engine/math-json";
import { ComputeEngine } from "@cortex-js/compute-engine";
import { parseCoefficient } from "./polynomial.ts";
import { checkProposal } from "./check.ts";
import { factorOverField } from "./field-factor.ts";
import { QQ, PolynomialElement } from "./rings.ts";
export {
  GF,
  quadraticExtension,
  parent,
  polynomialRing,
  QQ,
  ZZ,
} from "./rings.ts";

const engine = new ComputeEngine();

function rationalProposal(f: PolynomialElement) {
  // Use an internal symbol so even a generator named "Pi" is an indeterminate.
  const terms: MathJsonExpression[] = [];
  for (const [i, value] of f.coefficients.entries()) {
    const [n, d] = parseCoefficient(value);
    if (!n) continue;
    const c: MathJsonExpression =
      d === 1n
        ? { num: String(n) }
        : ["Rational", { num: String(n) }, { num: String(d) }];
    terms.push(i === 0 ? c : ["Multiply", c, ["Power", "x", i]]);
  }
  const operand: MathJsonExpression = terms.length ? ["Add", ...terms] : 0;
  const call = engine.box(["Factor", operand]);
  const raw = call.evaluate().json;
  const assessment = checkProposal(f.coefficients, raw);
  return { engine: "compute-engine", command: call.json, raw, engineVariable: "x", assessment };
}

export function factor(f: PolynomialElement) {
  if (!(f instanceof PolynomialElement))
    throw TypeError("factor expects an element of a polynomial ring");
  const R = f.parent;
  let result;
  if (R.baseRing === QQ) result = rationalProposal(f);
  else if (R.baseRing.characteristic || R.baseRing.extension)
    result = {
      engine: R.baseRing.extension
        ? R.baseRing.characteristic
          ? "finite extension root search"
          : "quadratic field discriminant"
        : "prime-field root search",
      assessment: factorOverField(f),
    };
  else
    throw RangeError(
      "Factorization over " + R.baseRing.name + " is not implemented",
    );

  const output = {
    ...R.description(),
    variable: R.variable,
    coefficients: f.coefficients,
    ...result,
  };
  const assessment = result.assessment;
  if (!assessment.factors)
    return { ...output, unit: undefined, factors: undefined };
  return {
    ...output,
    unit: R.baseRing.element(assessment.scalar),
    factors: assessment.factors.map((g) => ({
      factor: R.fromCoefficients(g.coefficients),
      multiplicity: g.multiplicity,
    })),
  };
}
