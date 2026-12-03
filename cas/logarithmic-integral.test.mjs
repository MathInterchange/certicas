import test from "node:test";
import assert from "node:assert/strict";
import { integrate } from "./integrate.ts";
import { encloseSpecial } from "./special-interval.ts";
import { logarithmicIntegral } from "./logarithmic-integral.ts";
test("li certifies the derivative and a separately bound Liouville obstruction", async () => {
  const input = ["Divide", 1, ["Ln", "x"]],
    { value, trace } = await integrate(input);
  assert.deepEqual(value, ["LogarithmicIntegral", "x"]);
  const proof = trace.steps[0].description.params.nonElementarity.steps[0];
  assert.equal(proof.assessment.status, "proven");
  assert.notEqual(
    proof.assessment.evidence.binding,
    trace.steps[0].assessment.evidence.binding,
  );
  assert.equal(logarithmicIntegral(input, []).assess(1).status, "unchecked");
  for (const [x, expected] of [
    [0.5, -0.37867104306108795],
    [2, 1.045163780117493],
  ]) {
    const [l, h] = encloseSpecial({
      head: "LogarithmicIntegral",
      argument: [x, x],
    });
    assert.ok(l <= expected && h >= expected && h - l < 1e-10);
  }
  assert.throws(() =>
    encloseSpecial({ head: "LogarithmicIntegral", argument: [0.9, 1.1] }),
  );
});
