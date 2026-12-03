import test from "node:test";
import assert from "node:assert/strict";
import { integrate } from "./integrate.ts";
import { primitiveContinuation } from "./primitive-continuation.ts";

test("a complex continuation replays the exact real claim and binds the literal candidate", async () => {
  const f = ["Power", "x", 2];
  const real = await integrate(f);
  const step = real.trace.steps[0],
    receipt = real.trace.context.received[0];
  const result = await primitiveContinuation(
    f,
    real.value,
    JSON.parse(step.proposal.raw.text),
    receipt,
  );
  assert.ok(result);
  assert.equal(
    result.trace.context.variables[0].membership.arguments[1].name,
    "C",
  );
  const extended = result.trace.steps[0].assessment;
  assert.equal(
    extended.evidence.artifact.realBinding,
    step.assessment.evidence.binding,
  );
  assert.notEqual(extended.evidence.binding, step.assessment.evidence.binding);
  assert.deepEqual(
    JSON.parse(result.trace.context.premises[0].expression.source.text),
    [
      "And",
      ["NotEqual", ["Im", "x"], 0],
      [
        "PrincipalPrimitivePath",
        f,
        real.value,
        ["List"],
        "x",
        [
          "List",
          0,
          ["Divide", -1, 8],
          ["Divide", 1, 8],
          ["Divide", -1, 4],
          ["Divide", 1, 4],
          ["Divide", -1, 2],
          ["Divide", 1, 2],
          -1,
          1,
          -2,
          2,
        ],
      ],
    ],
  );
  assert.equal(await primitiveContinuation(f, 7, 7, receipt), undefined);
});
