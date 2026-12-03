import test from "node:test";
import assert from "node:assert/strict";
import { rootSumPullback } from "./root-sum-pullback.ts";
test("the square factor, sheet and logarithmic residues are bound to the proposal", () => {
  const x = "x",
    s = ["Add", 1, ["Add", x, ["Power", x, 2]]],
    l = ["Add", 1, ["Multiply", 2, x]],
    y = ["Sqrt", ["Multiply", ["Power", s, 2], l]];
  const input = ["Divide", ["Add", x, y], ["Subtract", 1, y]],
    study = rootSumPullback(input, []);
  const value = study.value(),
    proof = study.assess(value);
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.artifact.square, ["1", "1", "1"]);
  assert.ok(JSON.stringify(value).includes('"RootSum"'));
  assert.equal(study.assess(x).status, "unchecked");
  assert.equal(
    rootSumPullback(["Sqrt", ["Add", 1, ["Power", x, 5]]], []),
    undefined,
  );
});
