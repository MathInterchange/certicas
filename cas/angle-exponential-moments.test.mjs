import test from "node:test";
import assert from "node:assert/strict";
import { exponentialChartMoments } from "./angle-exponential-moments.ts";
import { quarticDifferential } from "./quartic-differentials.ts";
import { shiftedSpecialMoment } from "./shifted-special-moments.ts";

test("the nested radical requires the exact cross coefficient", () => {
  const root = (v) => ["Sqrt", v];
  const inner = [
    "Add",
    ["Add", 2, ["Multiply", 2, "x"]],
    ["Multiply", root(8), root("x")],
  ];
  const f = root(["Add", ["Add", root(2), root("x")], root(inner)]);
  const q = quarticDifferential(f, []);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.equal(q.assess(["Negate", q.value()]).status, "unchecked");
  inner[2][1] = root(7);
  assert.equal(quarticDifferential(f, []), undefined);
});
test("arccosecant moment binds the weight and its non-elementarity claim", () => {
  const f = ["Multiply", ["Exp", ["Arccsc", ["Multiply", "k", "x"]]], "x"];
  const q = exponentialChartMoments(f, ["k"]);
  assert.equal(q.nonElementarity().status, "proven");
  assert.equal(q.assess(q.value()).status, "proven");
  f[2] = 2;
  assert.equal(exponentialChartMoments(f, ["k"]), undefined);
});
test("the zeta series and logarithmic coefficient are bound together", () => {
  const f = [
    "Divide",
    ["HurwitzZeta", 2, ["Add", "a", ["Multiply", "b", "x"]]],
    ["Power", "x", 3],
  ];
  const q = shiftedSpecialMoment(f, ["a", "b"]);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.equal(q.assess(q.value()[2]).status, "unchecked");
  f[1][1] = 3;
  assert.equal(shiftedSpecialMoment(f, ["a", "b"]), undefined);
});
