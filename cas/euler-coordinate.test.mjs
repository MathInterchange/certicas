import test from "node:test";
import assert from "node:assert/strict";
import { eulerCoordinate } from "./euler-coordinate.ts";
import { integrate, primitiveResult } from "./integrate.ts";

const q = ["Add", ["Subtract", 3, "x"], ["Multiply", 2, ["Power", "x", 2]]];
test("Euler's coordinate covers its rational anchor and keeps a cancelled source hole", async () => {
  const input = [
    "Divide",
    ["Divide", "x", "x"],
    ["Multiply", ["Add", 1, "x"], ["Sqrt", q]],
  ];
  const result = await integrate(input);
  const step = result.trace.steps[0];
  assert.equal(step.assessment.status, "proven");
  assert.deepEqual(step.assessment.evidence.artifact.point, ["1", "2"]);
  assert.ok(
    result.trace.context.premises.some(
      (p) => p.expression.source.text === '["NotEqual","x",0]',
    ),
  );
  assert.equal(
    (await primitiveResult(input, 0, 0, result.trace.context.received[0])).trace
      .steps[0].assessment.status,
    "unchecked",
  );
});
test("Euler reduction rejects singular conics and a second independent radical", () => {
  assert.equal(
    eulerCoordinate(["Sqrt", ["Power", ["Add", 1, "x"], 2]]),
    undefined,
  );
  assert.equal(
    eulerCoordinate([
      "Divide",
      ["Sqrt", q],
      ["Sqrt", ["Add", 1, ["Power", "x", 2]]],
    ]),
    undefined,
  );
});
