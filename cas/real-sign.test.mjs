import test from "node:test";
import assert from "node:assert/strict";
import {
  simplifySqrtSquare,
  splitSqrtSquare,
  checkSqrtSquare,
} from "./real-sign.ts";
const receipt = {
  id: "student",
  engine: "student",
  version: "1",
  command: "submit",
  representation: "MathJSON",
  premises: [],
};
test("a bare variable under real assumptions needs an actual nonnegative guard", async () => {
  const p = [
    { id: "weak", sign: "geq" },
    { id: "positive", sign: "gt" },
  ];
  const r = await simplifySqrtSquare("x", p);
  assert.deepEqual(r.trace.summary.used, ["weak"]);
  assert.deepEqual(r.trace.context.received[0].premises, ["weak", "positive"]);
  assert.deepEqual((await simplifySqrtSquare("x")).value, ["Abs", "x"]);
  const falseClaim = await checkSqrtSquare("x", [], "x", receipt);
  assert.equal(
    falseClaim.trace.steps[0].assessment.evidence.point.x.numerator,
    "-1",
  );
  const branches = await splitSqrtSquare("x");
  assert.deepEqual(
    branches.map((b) => b.value),
    [["Negate", "x"], "x"],
  );
  assert(branches.every((b) => b.trace.summary.status === "valid"));
});
test("zero needs both weak premises, inconsistent premises fail before solving", async () => {
  assert.deepEqual(
    (
      await simplifySqrtSquare("x", [
        { id: "l", sign: "leq" },
        { id: "g", sign: "geq" },
      ])
    ).trace.summary.used,
    ["l", "g"],
  );
  await assert.rejects(
    simplifySqrtSquare("x", [
      { id: "l", sign: "lt" },
      { id: "g", sign: "geq" },
    ]),
    /Inconsistent/,
  );
});
