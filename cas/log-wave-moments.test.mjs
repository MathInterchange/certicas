import test from "node:test";
import assert from "node:assert/strict";
import { logWaveMoments } from "./log-wave-moments.ts";
import { integrate } from "./integrate.ts";
test("bind a logarithmic wave to its original scale, weight and positive log argument", async () => {
  const L = ["Ln", ["Multiply", "b", "x"]],
    p = ["Multiply", ["Multiply", "a", ["Power", "x", "n"]], L];
  const f = ["Multiply", ["Multiply", ["Power", "x", "m"], ["Sin", p]], L],
    params = ["a", "b", "n", "m"];
  const plan = logWaveMoments(f, params);
  assert.deepEqual(plan.assess(plan.value()).used, ["log-positive"]);
  assert.equal(plan.assess(["Negate", plan.value()]).status, "unchecked");
  assert.equal(
    (await integrate(f, { parameters: params })).trace.summary.status,
    "valid",
  );
  assert.equal(
    logWaveMoments(["Sin", ["Multiply", "x", ["Ln", ["Add", "x", 1]]]], []),
    undefined,
  );
});
