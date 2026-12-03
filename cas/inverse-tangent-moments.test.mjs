import test from "node:test";
import assert from "node:assert/strict";
import { inverseTangentMoments } from "./inverse-tangent-moments.ts";
import { integrate } from "./integrate.ts";
test("polynomial inverse-tangent moments bind each beta and the original real branch", async () => {
  for (const [head, power, expected] of [
    ["Arctan", ["Power", "x", 3], []],
    ["Arctanh", ["Sqrt", "x"], ["real-root-domain", "real-inverse-domain"]],
  ]) {
    const angle = [head, ["Multiply", "c", power]],
      f = ["Multiply", ["Power", "x", 5], ["Add", "a", angle]];
    const p = inverseTangentMoments(f, ["a", "c"]),
      receipt = p.assess(p.value());
    assert.equal(receipt.status, "proven");
    assert.deepEqual(receipt.used, expected);
    assert.deepEqual(receipt.artifact.moments, [
      {
        degree: 6,
        beta: head === "Arctan" ? ["Divide", 3, 2] : ["Divide", 13, 2],
      },
    ]);
    assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
    assert.equal(
      (await integrate(f, { parameters: ["a", "c"] })).trace.summary.status,
      "valid",
    );
  }
  for (const f of [
    ["Arctan", ["Divide", "x", "x"]],
    ["Power", ["Arctan", "x"], 2],
    ["Arctanh", ["Multiply", "x", ["Sqrt", "x"]]],
    ["Multiply", "inverseTangentValue", ["Arctan", "x"]],
  ])
    assert.equal(inverseTangentMoments(f, []), undefined);
});
test("editing a proposed expression cannot change its reference certificate", () => {
  const plan = inverseTangentMoments(["Arctan", ["Sqrt", "x"]], []);
  const returned = plan.value();
  returned.splice(0, returned.length, "Add", "x", 17);
  assert.equal(plan.assess(returned).status, "unchecked");
  assert.equal(plan.assess(plan.value()).status, "proven");
});
test("integer substitution degree uses polynomial division and preserves the endpoint", () => {
  const t = ["Sqrt", "x"],
    angle = ["Arctan", t],
    plan = inverseTangentMoments(angle, []);
  assert.deepEqual(plan.value(), [
    "Subtract",
    ["Multiply", "x", angle],
    ["Subtract", t, angle],
  ]);
  const odd = inverseTangentMoments(["Arctanh", "x"], []);
  assert.match(JSON.stringify(odd.value()), /Ln/);
  assert.doesNotMatch(JSON.stringify(odd.value()), /Divide[^\]]*"x"/);
});
