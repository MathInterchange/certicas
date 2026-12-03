import test from "node:test";
import assert from "node:assert/strict";
import { integrate } from "./integrate.ts";
import { reciprocalWave } from "./reciprocal-wave.ts";
test("reciprocal products retain the input, including a removable hole", async () => {
  const D = ["Add", "a", ["Multiply", "b", ["Cos", "x"]]],
    input = ["Multiply", D, ["Power", D, -1]];
  const plan = reciprocalWave(input, ["a", "b"]);
  assert.equal(plan.assess(plan.value()).status, "proven");
  assert.ok(
    plan.premises.some(
      (p) => p.expression.source.text === JSON.stringify(["NotEqual", D, 0]),
    ),
  );
  const { trace } = await integrate(input, { parameters: ["a", "b"] });
  assert.equal(trace.summary.status, "valid");
  assert.equal(
    trace.steps[0].proposal.request.input.source.text,
    JSON.stringify(input),
  );
  assert.equal(reciprocalWave(["Power", D, -0.5], ["a", "b"]), undefined);
});
