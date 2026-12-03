import { readFileSync } from "node:fs";
import { proposeBatchedBasis, verifyGroebner } from "../cas/groebner.ts";
const jobs = readFileSync(
  new URL("./results/permuted-bases.jsonl", import.meta.url),
  "utf8",
)
  .trimEnd()
  .split("\n")
  .map((line) => JSON.parse(line));
const failed = new Set(jobs.filter((r) => !r.basisRows).map((r) => r.case));
const archive = readFileSync(
  new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
);
for (const line of archive.trimEnd().split("\n")) {
  const { family, index, mode, input } = JSON.parse(line),
    id = family + index;
  if (mode !== "kernel" || !failed.has(id)) continue;
  const source = { ...input, characteristic: 1073741827 },
    start = performance.now();
  const trial = {
    case: id,
    method: "forward sparse F4, original variable priority",
    sourceCharacteristic: input.characteristic,
    prime: source.characteristic,
    termBudget: 24000000,
  };
  try {
    const proposal = proposeBatchedBasis(source, trial.termBudget, true);
    trial.basisRows = proposal.basis.length;
    trial.check = verifyGroebner(source, proposal).status;
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
    trial.stop = error.message;
  }
  trial.elapsedMs = Math.round(performance.now() - start);
  console.log(JSON.stringify(trial));
}
