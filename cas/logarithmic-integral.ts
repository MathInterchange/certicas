import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { mathExpression } from "./mathjson.ts";
import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const L: F = ["Ln", "x"];
const li: F = ["LogarithmicIntegral", "x"];
const difference: F = ["Subtract", "x", L],
  sum: F = ["Add", "x", L];
const logs: F = [
  "Divide",
  ["Subtract", ["Ln", ["Power", sum, 2]], ["Ln", ["Power", difference, 2]]],
  4,
];
const reason =
  "Put t=log(x). After removing the elementary logarithmic derivative, the remaining differential is exp(t)/t dt. Liouville’s exponential criterion requires a rational R(t) satisfying R′+R=1/t. If R is regular at zero the left side is regular. If R has a pole of order m≥1, the left side has order m+1≥2. Both contradict the simple pole.";
export function logarithmicIntegral(input: F, parameters: readonly string[]) {
  if (
    parameters.length ||
    typeof input !== "object" ||
    input[0] !== "Divide" ||
    input.length !== 3 ||
    !JSON.stringify(input).includes('["Ln","x"]')
  )
    return;
  const K = new SparseRing(["X", "L"], "lex"),
    X = K.generator("X"),
    l = K.generator("L"),
    one = K.constant(1);
  const atoms = new Map<string, F>([
    [JSON.stringify("x"), "X"],
    [JSON.stringify(L), "L"],
  ]);
  const N = expand(K, renameAtoms(input[1], atoms)),
    D = expand(K, renameAtoms(input[2], atoms));
  if (!N || !D?.terms.length) return;
  // d(log((x+l)^2)/4 - log((x-l)^2)/4) = (1-l)/(x²-l²).
  const delta = X.pow(2).sub(l.pow(2));
  const plain = N.mul(l).equals(D);
  const identity = () =>
    plain
      ? N.mul(l).equals(D)
      : N.mul(l)
          .mul(delta)
          .equals(D.mul(delta.add(l.mul(one.sub(l)))));
  if (!identity()) return;
  const result: F = plain ? li : ["Add", li, logs];
  const premises = [
    ["source-defined", ["NotEqual", input[2], 0]],
    ["logarithmic-chart", ["HolomorphicExpression", result, "x"]],
  ].map(([id, f]) => ({
    id: id as string,
    expression: mathExpression(f as F),
  }));
  return {
    method:
      "Liouville reduction in the exponential field and exact logarithmic differentiation",
    complexVariable: true,
    premises,
    value: () => structuredClone(result),
    nonElementarity: (): Verdict => ({
      status: "proven",
      reason,
      used: premises.map((p) => p.id),
      artifact: {
        field: "C(t,exp(t))",
        substitution: "t=log(x)",
        residue: "1/t",
        rhsPoleOrder: 1,
        regularCase: 0,
        polarCase: "m+1 for m>=1",
        elementaryPart: plain ? 0 : logs,
      },
    }),
    assess(candidate: F): Verdict {
      if (JSON.stringify(candidate) !== JSON.stringify(result) || !identity())
        return {
          status: "unchecked",
          reason:
            "The submitted form has no matching logarithmic-derivative certificate.",
          open: ["logarithmic_derivative"],
        };
      return {
        status: "proven",
        reason:
          "On the declared sheets li′(x)=1/log(x). The elementary logarithms differentiate by the chain rule. Cross multiplication in Q[X,L] verifies the derivative against the source numerator and denominator.",
        used: premises.map((p) => p.id),
        artifact: {
          field: "QQ[X,L]",
          logDerivative: "1/X",
          elementaryDerivative: plain ? "0" : "(1-L)/(X^2-L^2)",
          residualNumerator: "0",
          nonElementarity: reason,
        },
      };
    },
  };
}
