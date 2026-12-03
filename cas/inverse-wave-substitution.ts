// Set t = inverse(h(x)). The transformed differential is a finite
// trigonometric or hyperbolic product times a power of an affine function of t.
import type { Formula } from "./logarithmic.ts";
import { shiftedWave } from "./shifted-wave.ts";
import { harmonicMoments } from "./harmonic-moments.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { pullCoordinate, pushCoordinate } from "./trig-substitution.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const inversePairs = new Map([
  ["Arcsin", ["Sin", "Cos"]],
  ["Arccos", ["Cos", "Sin"]],
  ["Arcsinh", ["Sinh", "Cosh"]],
  ["Arccosh", ["Cosh", "Sinh"]],
]);
function inverse(f: Formula): readonly [string, ...Formula[]] | undefined {
  if (typeof f !== "object") return;
  if (f.length === 2 && inversePairs.has(f[0])) return f;
  for (const arg of f.slice(1)) {
    const found = inverse(arg);
    if (found) return found;
  }
}
function powerDegree(f: Formula) {
  if (f === 1) return 0;
  if (f === "x") return 1;
  if (
    typeof f === "object" &&
    f.length === 3 &&
    f[0] === "Power" &&
    f[1] === "x" &&
    typeof f[2] === "number" &&
    Number.isInteger(f[2]) &&
    f[2] >= 1 &&
    f[2] <= 11
  )
    return f[2];
}
const pow = (v: Formula, n: number): Formula => (n === 1 ? v : ["Power", v, n]);

export function inverseWaveSubstitution(
  input: Formula,
  parameters: readonly string[],
) {
  if (typeof input !== "object") return;
  const inv = inverse(input);
  if (!inv) return;
  let k = 0,
    weight: Formula = input;
  const reciprocal = input[0] === "Divide";
  if (reciprocal || input[0] === "Multiply") {
    if (input.length !== 3) return;
    const [left, right] = input.slice(1);
    const leftDegree = powerDegree(left),
      rightDegree = powerDegree(right);
    if (leftDegree !== undefined) {
      k = leftDegree;
      weight = right;
    } else if (!reciprocal && rightDegree !== undefined) {
      k = rightDegree;
      weight = left;
    } else return;
  }
  const tWeight = pullCoordinate(weight, inv);
  if (tWeight === undefined) return;
  const arg = inv[1],
    ring = new SparseRing(["x", ...parameters], "lex");
  const affine = expand(ring, arg);
  if (
    !affine ||
    affine.terms.some(([e]) => e[0] > 1) ||
    (k && coefficientX(affine, 0).terms.length)
  )
    return;
  const slope = polynomialFormula(coefficientX(affine, 1));
  if (slope === undefined || slope === 0) return;
  const [wave, jacobian] = inversePairs.get(inv[0])!;
  const differential: Formula = [jacobian, "x"];
  const waves: Formula = k
    ? ["Multiply", pow([wave, "x"], k), differential]
    : differential;
  let amplitude = tWeight;
  if (reciprocal) {
    // At an admitted reciprocal the original denominator is nonzero.
    // Negating the exponent therefore preserves its real value, including
    // negative bases admitted by an odd-denominator rational power.
    if (
      typeof tWeight === "object" &&
      tWeight.length === 2 &&
      tWeight[0] === "Sqrt"
    )
      amplitude = ["Power", tWeight[1], ["Divide", -1, 2]];
    else if (
      typeof tWeight === "object" &&
      tWeight.length === 3 &&
      tWeight[0] === "Power"
    )
      amplitude = ["Power", tWeight[1], ["Negate", tWeight[2]]];
    else amplitude = ["Power", tWeight, -1];
  }
  const transformed: Formula = ["Multiply", amplitude, waves];
  const inner = k
    ? harmonicMoments(transformed, parameters)
    : shiftedWave(transformed, parameters);
  if (!inner) return;
  const F = inner.value();
  const sign = inv[0] === "Arccos" ? -1 : 1;
  const moving: Formula = ["Divide", pushCoordinate(F, inv), pow(slope, k + 1)];
  const signed: Formula = sign === 1 ? moving : ["Negate", moving];
  const monomial: Formula = k ? ["Divide", pow("x", k + 1), k + 1] : "x";
  const stationary: Formula = [
    reciprocal ? "Divide" : "Multiply",
    monomial,
    weight,
  ];
  const value: Formula =
    typeof slope === "number"
      ? signed
      : ["Which", ["Equal", slope, 0], stationary, "True", signed];
  const guard: Formula | undefined =
    inv[0] === "Arccosh"
      ? ["GreaterEqual", arg, 1]
      : inv[0] === "Arcsinh"
        ? undefined
        : ["LessEqual", ["Abs", arg], 1];
  const premises = guard
    ? [{ id: "inverse-real-domain", expression: mathExpression(guard) }]
    : [];
  if (reciprocal)
    premises.push({
      id: "inverse-weight-nonzero",
      expression: mathExpression(["NotEqual", weight, 0]),
    });
  function assess(candidate: Formula): Verdict {
    const checked = inner!.assess(F);
    if (
      JSON.stringify(value) !== JSON.stringify(candidate) ||
      checked.status !== "proven"
    )
      return {
        status: "unchecked",
        reason:
          "The inverse substitution or its transformed differential is unresolved.",
        open: ["inverse_substitution_derivative"],
      };
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      reason:
        "On each open branch the forward function inverts the submitted coordinate. Its signed derivative gives the transformed differential. Continuity extends the primitive derivative one-sidedly at every admitted endpoint. With stationary argument the weight is constant.",
      artifact: {
        coordinate: inv,
        forward: wave,
        jacobian,
        sign,
        slope,
        monomialDegree: k,
        transformed,
        innerCertificate: checked.artifact,
      },
    };
  }
  return {
    method: "substitution of the real inverse-function argument",
    value: () => value,
    premises,
    assess,
  };
}
