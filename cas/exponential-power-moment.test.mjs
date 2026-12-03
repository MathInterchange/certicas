import test from "node:test";
import assert from "node:assert/strict";
import { exponentialPowerMoment } from "./exponential-power-moment.ts";
test("weighted Gaussian and homographic exponentials retain their actual phases", () => {
  const w = ["Power", ["Add", 1, "x"], "m"];
  for (const phase of [
    ["Add", 1, ["Power", "x", 2]],
    ["Divide", ["Add", 5, "x"], ["Add", 3, "x"]],
  ]) {
    const p = exponentialPowerMoment(
        ["Multiply", w, ["Power", "f", phase]],
        ["m", "f"],
      ),
      proof = p.assess(p.value());
    assert.deepEqual(proof.artifact.phase, phase);
    assert.equal(proof.status, "proven");
    assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
  }
  const g = exponentialPowerMoment(
    ["Power", "f", ["Add", ["Power", "x", 2], "x"]],
    ["f"],
  );
  assert.ok(JSON.stringify(g.value()).includes("Erfi"));
  assert.ok(g.assess(g.value()).reason.includes("Liouville"));
});
test("an inverse-square phase has a quadratic exponential in the reciprocal coordinate", () => {
  const d = ["Add", "a", ["Multiply", "b", "x"]];
  const f = [
    "Divide",
    ["Power", "f", ["Divide", "c", ["Power", d, 2]]],
    ["Power", "x", 2],
  ];
  const study = exponentialPowerMoment(f, ["a", "b", "c", "f"]);
  const proof = study.assess(study.value());
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.artifact.coordinate, ["Divide", 1, d]);
  assert.ok(proof.artifact.nonElementarity.includes("nonzero"));
  assert.equal(study.assess(f).status, "unchecked");
});
