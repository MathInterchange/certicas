import test from "node:test";
import assert from "node:assert/strict";
import { eulerWavePullback } from "./euler-wave-pullback.ts";
test("rationalizing a circular wave binds the half-angle Jacobian", () => {
  const f = [
      "Multiply",
      ["Ln", ["Sin", "x"]],
      ["Sqrt", ["Add", 1, ["Sin", "x"]]],
    ],
    s = eulerWavePullback(f, []);
  const proof = s.assess(s.value());
  assert.deepEqual(proof.artifact.coordinate, ["Tan", ["Divide", "x", 2]]);
  assert.equal(proof.status, "proven");
  assert.equal(s.assess(["Ln", "x"]).status, "unchecked");
});
