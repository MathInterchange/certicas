// Alternate variable priority over a single prime before attempting a lift.
import { readFileSync } from "node:fs";
import { performance } from "node:perf_hooks";
import {
  changeBasisOrder,
  proposeBatchedBasis,
  standardMonomials,
  proposeGroebner,
  verifyGroebner,
} from "../cas/groebner.ts";

const indices = new Set([
  7, 8, 9, 10, 15, 17, 18, 21, 22, 29, 33, 34, 35, 36, 37,
]);
const prime = 1073741827;
for (const line of readFileSync(
  new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
)
  .trimEnd()
  .split("\n")) {
  const { family, index, mode, input } = JSON.parse(line);
  if (family !== "G" || mode !== "kernel" || !indices.has(index)) continue;
  const source = {
    ...input,
    characteristic: prime,
    variables: [...input.variables].reverse(),
  };
  const result = {
    case: "G" + index,
    method: "reversed variable order, prime-field F4",
    sourceCharacteristic: input.characteristic,
    trialCharacteristic: prime,
    variables: source.variables,
    termBudget: 24000000,
  };
  const start = performance.now();
  try {
    const proposal = proposeBatchedBasis(source, result.termBudget);
    result.basisRows = proposal.basis.length;
    result.dimension = standardMonomials(
      source,
      proposal,
      512,
    ).monomials.length;
    result.stage = "alternate-order modular proposal";
    const returned = changeBasisOrder(
      source,
      proposal,
      input.variables,
      result.termBudget,
    );
    result.fglmOperations = returned.operations;
    result.targetBasisRows = returned.basis.length;
    const target = { ...input, characteristic: prime };
    const pairs = proposeGroebner(target, result.termBudget).pairs;
    const checked = verifyGroebner(target, { basis: returned.basis, pairs });
    result.targetFieldCheck = checked.status;
    result.stage = "FGLM to the requested order over the trial prime";
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
    result.stop = error.message;
  }
  result.elapsedMs = Math.round(performance.now() - start);
  console.log(JSON.stringify(result));
}
