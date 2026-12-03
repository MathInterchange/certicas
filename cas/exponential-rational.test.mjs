import test from "node:test";
import assert from "node:assert/strict";
import { integrate, primitiveResult } from "./integrate.ts";
import { exponentialRational } from "./exponential-rational.ts";

test("the exponential differential equation gives a rational multiplier over a nonsplit denominator", async () => {
  const q = ["Add", ["Power", "x", 2], 1],
    exp = ["Exp", ["Multiply", 2, "x"]];
  const f = [
    "Divide",
    ["Multiply", exp, ["Subtract", ["Multiply", 2, q], ["Multiply", 2, "x"]]],
    ["Power", q, 2],
  ];
  const { trace, value } = await integrate(f);
  const a = trace.steps[0].assessment;
  assert.equal(a.status, "proven");
  assert.deepEqual(a.evidence.artifact.B, ["0"]);
  assert.deepEqual(a.evidence.artifact.U, ["1"]);
  assert.deepEqual(a.evidence.artifact.V, ["1", "0", "1"]);
  assert.equal(JSON.stringify(value).includes("ExpIntegralEi"), false);
});

test("repeated exponential poles leave an exact Ei residue and retain the original holes", async () => {
  const q = ["Subtract", "x", 1],
    exponential = ["Exp", ["Multiply", 2, "x"]];
  const f = [
    "Multiply",
    ["Divide", "x", "x"],
    ["Divide", exponential, ["Power", q, 2]],
  ];
  const { trace, value } = await integrate(f);
  const a = trace.steps[0].assessment;
  assert.equal(a.status, "proven");
  assert.deepEqual(a.evidence.artifact.residues, [{ root: "1", residue: "2" }]);
  assert.equal(trace.context.premises.length, 2);
  const altered = structuredClone(value);
  altered[2] = 0;
  assert.equal(
    (await primitiveResult(f, altered, altered, trace.context.received[0]))
      .trace.steps[0].assessment.status,
    "unchecked",
  );
  assert.equal(
    exponentialRational(["Divide", exponential, ["Add", ["Power", "x", 2], 1]]),
    undefined,
  );
});
