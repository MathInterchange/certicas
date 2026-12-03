import test from "node:test";
import assert from "node:assert/strict";
import { definiteMoment } from "./definite-moments.ts";
import { standardLimit } from "./standard-limit.ts";
test("improper exponential moments keep both convergence checks and the rate scale", () => {
  const x = "t",
    bounds = ["Tuple", x, 0, "PositiveInfinity"];
  const moment = (r) => [
    "Integrate",
    ["Divide", ["Power", x, 3], ["Subtract", ["Exp", ["Multiply", r, x]], 1]],
    bounds,
  ];
  const p = definiteMoment(moment(2));
  assert.equal(p.assess(["Divide", ["Power", "Pi", 4], 240]).status, "proven");
  assert.equal(
    p.assess(["Divide", ["Power", "Pi", 4], 15]).status,
    "unchecked",
  );
  assert.equal(definiteMoment(moment(-2)), undefined);
  const diff = [
    "Subtract",
    ["Exp", ["Multiply", -3, x]],
    ["Exp", ["Negate", x]],
  ];
  const q = definiteMoment(["Integrate", ["Divide", diff, x], bounds]);
  assert.equal(q.assess(["Ln", ["Divide", 1, 3]]).status, "proven");
  assert.equal(q.assess(["Ln", 3]).status, "unchecked");
});
test("two-sided sine limits use both slopes", () => {
  const v = standardLimit([
    "Limit",
    [
      "Function",
      ["Divide", ["Sin", ["Multiply", 6, "u"]], ["Multiply", -2, "u"]],
      "u",
    ],
    0,
  ]);
  assert.equal(v.value, -3);
  assert.equal(v.assess(-3).status, "proven");
  assert.equal(v.assess(1).status, "refuted");
});

test("Bezout coefficients and monic divisibility certify even with a zero input", async () => {
  const { checkedOperation } = await import("./compute.ts");
  const f = ["Subtract", ["Power", "v", 2], 1],
    g = ["Subtract", "v", 1];
  for (const [a, b] of [
    [f, g],
    [0, ["Multiply", 3, g]],
  ]) {
    const job = checkedOperation(["PolynomialGCD", a, b, "v"]);
    assert.equal(job.assess(g).status, "proven");
    assert.notEqual(job.assess(1).status, "proven");
  }
});
