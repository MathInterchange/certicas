import { checkSqrtSquare, simplifySqrtSquare } from "../cas/real-sign.ts";
export const assumptionJob = {
  id: "D22",
  index: 22,
  family: "D",
  operation: "assume_simplify",
  source: {
    expression: ["Sqrt", ["Power", "x", 2]],
    premises: [{ id: "x.positive", sign: "gt" }],
  },
};
export async function evaluateSign(request, createEngine, onAttempt) {
  const { source, mode } = request;
  let result;
  if (mode === "compute-engine") {
    const { engine, version } = createEngine();
    const assume = ["Greater", "x", 0];
    const reported = engine.assume(assume);
    const input = engine.box(source.expression);
    const receipt = {
      id: "compute-engine",
      engine: "Compute Engine",
      version,
      representation: "MathJSON",
      command: JSON.stringify({ assume, simplify: source.expression }),
      premises: ["x.positive"],
      native: [
        {
          syntax: "json",
          text: JSON.stringify({ assume, reported, boxedInput: input.json }),
        },
      ],
      settings: { timeLimit: request.budgetMs },
    };
    onAttempt(receipt);
    const raw = input.simplify().json;
    result = await checkSqrtSquare("x", source.premises, raw, receipt);
  } else {
    result = await simplifySqrtSquare("x", source.premises);
    onAttempt(result.trace.context.received[0]);
  }
  const verdict =
    result.value === "x"
      ? "verified"
      : result.trace.summary.status === "refuted"
        ? "wrong"
        : "unsolved";
  return { outcome: "answer", benchmarkVerdict: verdict, ...result };
}
