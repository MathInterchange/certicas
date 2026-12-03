import {
  invariantCommand,
  polynomialInvariant,
  checkInvariant,
} from "../cas/elimination.ts";
import { translate } from "./primitives.mjs";
const x2 = ["Power", "x", 2];
const monic = (k) => ["Add", ["Add", x2, ["Multiply", k, "x"]], 1];
export const invariantJobs = [
  [
    15,
    "resultant x^2+ax+1, x^2+bx+1",
    {
      kind: "Resultant",
      variable: "x",
      parameters: ["a", "b"],
      left: monic("a"),
      right: monic("b"),
    },
  ],
  [
    16,
    "discriminant ax^2+bx+c",
    {
      kind: "Discriminant",
      variable: "x",
      parameters: ["a", "b", "c"],
      polynomial: [
        "Add",
        ["Add", ["Multiply", "a", x2], ["Multiply", "b", "x"]],
        "c",
      ],
    },
  ],
  [
    19,
    "det [[a,b],[c,x]]",
    {
      kind: "Determinant",
      parameters: ["a", "b", "c", "x"],
      matrix: [
        ["a", "b"],
        ["c", "x"],
      ],
    },
  ],
].map(([index, original, source]) => ({
  id: "D" + index,
  index,
  family: "D",
  original,
  source,
  parameters: source.parameters,
  operation: "polynomial_invariant",
}));
export function replayInvariant(source, raw, receipt) {
  return checkInvariant(
    source,
    receipt.engine === "checked-cas" ? raw : translate(raw),
    receipt,
    raw,
  );
}
export async function evaluateInvariant(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  if (mode !== "compute-engine") {
    const result = await polynomialInvariant(source);
    onAttempt(result.trace.context.received[0]);
    if (mode === "kernel" || result.trace.summary.status === "valid")
      return { outcome: "answer", ...result };
    process.send({ intermediate: result });
  }
  const { engine, version } = createEngine(),
    call = engine.box(invariantCommand(source));
  const receipt = {
    id: "compute-engine",
    engine: "Compute Engine",
    version,
    representation: "MathJSON",
    command: JSON.stringify(call.json),
    settings: { timeLimit: budgetMs },
  };
  onAttempt(receipt);
  const result = call.evaluate(),
    raw = result.json;
  if (result.has(source.kind) || result.has("Error"))
    return { outcome: "unevaluated", raw, benchmarkVerdict: "unsolved" };
  return {
    outcome: "answer",
    ...(await replayInvariant(source, raw, receipt)),
  };
}
