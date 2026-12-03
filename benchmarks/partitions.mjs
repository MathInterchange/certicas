import { partitions, checkPartitionCount } from "../cas/partitions.ts";
export const partitionJob = {
  id: "E87",
  index: 87,
  family: "E",
  operation: "partition_count",
  source: 200,
};
function integer(raw) {
  if (Number.isSafeInteger(raw)) return String(raw);
  const text = raw?.num ?? raw;
  if (typeof text === "string" && /^-?(0|[1-9]\d*)$/.test(text)) return text;
}
export function replayPartitions(source, raw, receipt) {
  const v = integer(raw);
  if (v === undefined) throw Error("Missing exact partition count");
  return checkPartitionCount(source, v, receipt, raw);
}
export async function evaluatePartitions(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  let r;
  if (mode !== "compute-engine") {
    r = await partitions(source);
    onAttempt(r.trace.context.received[0]);
  }
  if (
    !r ||
    (mode === "kernel-with-fallback" && r.trace.summary.status !== "valid")
  ) {
    if (r) process.send({ intermediate: r });
    const { engine, version } = createEngine(),
      call = engine.box(["PartitionsP", source]);
    const receipt = {
      id: "compute-engine",
      engine: "Compute Engine",
      version,
      command: JSON.stringify(call.json),
      representation: "MathJSON",
      settings: { timeLimit: budgetMs },
    };
    onAttempt(receipt);
    const result = call.evaluate(),
      raw = result.json;
    if (result.has("PartitionsP") || result.has("Error"))
      return { outcome: "unevaluated", raw, benchmarkVerdict: "unsolved" };
    if (integer(raw) === undefined)
      return { outcome: "unevaluated", raw, benchmarkVerdict: "unverified" };
    r = await replayPartitions(source, raw, receipt);
  }
  // E87 compares the exact returned integer to this pinned literal.
  if (source !== partitionJob.source) throw Error("Unexpected E87 input");
  return {
    outcome: "answer",
    benchmarkVerdict: BigInt(r.value) === 3972999029388n ? "verified" : "wrong",
    benchmarkEvidence: {
      verifier: "E87 check_integer",
      expected: "3972999029388",
    },
    ...r,
  };
}
