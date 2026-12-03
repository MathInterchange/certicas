import test from "node:test";
import assert from "node:assert/strict";
import { dRequests } from "./d-requests.mjs";
import { eRequests } from "./e-requests.mjs";
import { checkCoverage, nativeCoverage } from "./coverage-probe.mjs";
import inventory from "./results/coverage-inventory.json" with { type: "json" };
const get = (id) => [...dRequests, ...eRequests].find((j) => j.id === id);
const receipt = {
  id: "kernel",
  engine: "checked-cas",
  version: "0.1.0",
  command: "solve",
  representation: "MathJSON",
};
test("each additional D and E request binds to one executable declaration", () => {
  assert.equal(dRequests.length, 14);
  assert.equal(eRequests.length, 96);
  const cases = [...dRequests, ...eRequests];
  assert.equal(new Set(cases.map((c) => c.id)).size, cases.length);
  for (const c of cases) {
    const upstream = inventory.cases.find((j) => j.id === c.id);
    assert.equal(c.original, upstream.name);
    assert.equal(c.index, upstream.index);
    assert.ok(Boolean(c.source.command) !== Boolean(c.source.recipe));
  }
});
test("PDE and Jacobian claims bind the actual problem and submitted proposal", async () => {
  for (const id of ["E75", "E76", "E104", "E106"]) {
    const s = get(id).source,
      result = nativeCoverage(s);
    const { trace } = await checkCoverage(s, result.value, receipt);
    assert.deepEqual(
      JSON.parse(trace.steps[0].proposal.request.input.source.text),
      s,
    );
    assert.equal(trace.summary.status, "valid");
    assert.notEqual(
      trace.steps[0].proposal.request.relation.kind,
      "defined_and_equal",
    );
    assert.notEqual(
      (await checkCoverage(s, "someCandidate", receipt)).trace.summary.status,
      "valid",
    );
  }
});
test("a backend evaluation on an unsupported claim remains unchecked", async () => {
  const { trace } = await checkCoverage(get("D6").source, 7, receipt);
  assert.equal(trace.summary.status, "incomplete");
  assert.ok(trace.steps[0].assessment.remaining.length);
});

test("the requested relation is part of kernel dispatch", () => {
  const source = get("E104").source;
  assert.equal(
    nativeCoverage({ ...source, relation: "complete_solution_set" }),
    undefined,
  );
  assert.equal(
    nativeCoverage({ ...source, relation: "jacobian_of_model" }).relation,
    "jacobian_of_model",
  );
});
