import {
  sumInput,
  sumPolynomialGeometric,
  sumResult,
} from "../cas/summation.ts";
import { translate } from "./primitives.mjs";
export const sumJobs = [
  ["D", 12, "sum k^2, k=1..n closed form", "k", "n", [0, 0, 1], 1],
  ["E", 27, "Arithmetic-geometric", "n", "PositiveInfinity", [0, 0, 1], "1/2"],
  ["E", 30, "A closed form in n", "k", "n", [0, 1], 2],
].map(([family, index, original, k, upper, coefficients, ratio]) => ({
  family,
  index,
  original,
  id: family + index,
  operation: "sum_polynomial_geometric",
  parameters: upper === "PositiveInfinity" ? [] : [upper],
  source: { index: k, upper, coefficients, ratio },
}));

export async function evaluateSum(request, createEngine, onAttempt) {
  const { source, mode, budgetMs } = request;
  if (mode !== "compute-engine") {
    const result = await sumPolynomialGeometric(source);
    onAttempt(result.trace.context.received[0]);
    if (mode === "kernel" || result.trace.summary.status === "valid")
      return { outcome: "answer", ...result };
    process.send({ intermediate: result });
  }
  const { engine, version } = createEngine();
  const finite = source.upper !== "PositiveInfinity";
  const assumptions = [];
  if (finite) {
    engine.declare(source.upper, "integer");
    const condition = ["GreaterEqual", source.upper, 0];
    assumptions.push({
      declare: [source.upper, "integer"],
      assume: condition,
      reply: engine.assume(condition),
    });
  }
  const command = engine.box(sumInput(source));
  const receipt = {
    id: "compute-engine",
    engine: "Compute Engine",
    version,
    representation: "MathJSON",
    command: JSON.stringify(command.json),
    premises: finite ? ["nonnegative-upper"] : [],
    settings: { timeLimit: budgetMs },
    native: assumptions.map((a) => ({
      syntax: "json",
      text: JSON.stringify(a),
    })),
  };
  onAttempt(receipt);
  const evaluated = command.evaluate(),
    raw = evaluated.json;
  if (evaluated.has("Sum") || evaluated.has("Error"))
    return { outcome: "unevaluated", benchmarkVerdict: "unsolved", raw };
  return {
    outcome: "answer",
    ...(await sumResult(source, translate(raw), receipt, raw)),
  };
}
