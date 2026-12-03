// Reconstruct the checked real lemma from the stored candidate and actual producer.
import assert from "node:assert/strict";
import { readFileSync, writeFileSync } from "node:fs";
import { primitiveContinuation } from "../cas/primitive-continuation.ts";
import { withRoute } from "./route.mjs";

const results = new URL("./results/", import.meta.url),
  output = new Map();
for (const line of readFileSync(new URL("comparison.jsonl", results), "utf8")
  .trimEnd()
  .split("\n")) {
  const r = JSON.parse(line);
  if (
    !["F", "H"].includes(r.family) ||
    !["verified", "verified_numeric", "unverified"].includes(
      r.benchmarkVerdict,
    ) ||
    r.trace?.summary.status !== "valid" ||
    r.trace.steps.length !== 1 ||
    r.trace.context.variables.find((v) => v.name === "x")?.membership
      .arguments[1].name !== "R"
  )
    continue;
  const step = r.trace.steps[0],
    binding = step.assessment.evidence.binding;
  if (output.has(binding)) continue;
  const producer = r.trace.context.received.find((v) => v.id === step.receipt);
  const raw = JSON.parse(step.proposal.raw.text);
  const input = JSON.parse(step.proposal.request.input.source.text),
    value = JSON.parse(step.proposal.value.source.text);
  assert.deepEqual(input, r.input);
  assert.deepEqual(value, r.value);
  const extended = await primitiveContinuation(input, value, raw, producer, {
    parameters: r.parameters,
    ...r.trace.context.settings["checked-cas"],
  });
  if (!extended) continue;
  const lemma = await withRoute(
    extended.real,
    r.attempts,
    r.intermediate,
    r.selectedAttempt,
  );
  assert.equal(lemma.steps[0].assessment.evidence.binding, binding);
  const trace = await withRoute(
    extended.trace,
    r.attempts,
    r.intermediate,
    r.selectedAttempt,
  );
  trace.steps[0].assessment.evidence.artifact.realBinding = binding;
  output.set(binding, { binding, trace });
}
const destination = new URL("primitive-continuations.jsonl", results);
const content = Array.from(
  output.values(),
  (r) => JSON.stringify(r) + "\n",
).join("");
if (process.argv.includes("--check")) {
  if (readFileSync(destination, "utf8") !== content)
    throw Error("Stored continuation differs from exact replay");
} else writeFileSync(destination, content);
