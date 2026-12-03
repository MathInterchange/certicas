import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

// Integer monomial moments of the upper incomplete gamma on its principal chart.
export function upperGammaMoment(input: F, parameters: readonly string[]) {
  let gamma: F = input,
    order = 0;
  if (
    typeof input === "object" &&
    (input[0] === "Multiply" || input[0] === "Divide") &&
    input.length === 3
  ) {
    const index =
      typeof input[1] === "object" && input[1][0] === "Gamma" ? 1 : 2;
    if (input[0] === "Divide" && index !== 1) return;
    gamma = input[index];
    const factor = input[3 - index];
    if (factor === "x") order = 1;
    else if (
      typeof factor === "object" &&
      factor[0] === "Power" &&
      factor.length === 3 &&
      factor[1] === "x" &&
      typeof factor[2] === "number" &&
      Number.isSafeInteger(factor[2])
    )
      order = factor[2];
    else return;
    if (input[0] === "Divide") order = -order;
  }
  if (
    typeof gamma !== "object" ||
    gamma[0] !== "Gamma" ||
    gamma.length !== 3 ||
    typeof gamma[1] !== "number" ||
    !Number.isSafeInteger(gamma[1]) ||
    order === -1
  )
    return;
  const s = gamma[1],
    z = gamma[2],
    h = order + 1;
  if (!Number.isSafeInteger(h) || !Number.isSafeInteger(s + h)) return;
  const poly = expand(new SparseRing(["x", ...parameters], "lex"), z);
  if (!poly || poly.terms.some(([v]) => v[0] > 1)) return;
  const a = polynomialFormula(coefficientX(poly, 0)),
    b = polynomialFormula(coefficientX(poly, 1));
  if (a === undefined || b === undefined || b === 0 || (a !== 0 && order !== 0))
    return;
  const shifted = a !== 0,
    power = shifted ? z : "x",
    scale = shifted ? 1 : pow(b, h);
  const boundary = mul(pow(power, h), gamma);
  const shape = s + h;
  const second = div([shape > 0 ? "LowerGamma" : "Gamma", shape, z], scale);
  const value = div(
    shape > 0 ? add(boundary, second) : sub(boundary, second),
    shifted ? b : h,
  );
  const guards: [string, F][] = [
    ["gamma-argument-chart", ["Greater", ["Re", z], 0]],
  ];
  if (typeof b !== "number")
    guards.push(["gamma-affine-slope", ["NotEqual", b, 0]]);
  const premises = guards.map(([id, g]) => ({
    id,
    expression: mathExpression(g),
  }));
  return {
    method: "integrate an upper incomplete gamma moment by parts",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      if (JSON.stringify(value) !== JSON.stringify(candidate))
        return {
          status: "unchecked",
          open: ["incomplete_gamma_boundary_term"],
          reason:
            "The boundary term or the shifted-order gamma differs from the checked recurrence.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "The derivative of the upper incomplete gamma in z is −exp(−z) z^(s−1); the lower gamma has the opposite derivative. The shifted-order term cancels the gamma derivative in the boundary term. The affine slope and the monomial derivative restore the integrand.",
        artifact: {
          shape: s,
          shiftedShape: shape,
          argument: z,
          weightDegree: order,
          ...(s <= 0
            ? {
                nonElementarity:
                  "For integer s≤0 the gamma recurrence reduces the input to a nonzero rational multiple of Γ(0,z) plus an elementary function. The Liouville criterion for exp(−z)/z would require rational R with R′−R=1/z. A pole of R at zero gives a pole of order at least two on the left, while regular R gives no pole. Hence the input, and therefore its primitive, is non-elementary.",
              }
            : {}),
        },
      };
    },
  };
}
