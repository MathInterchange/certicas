import test from "node:test";
import assert from "node:assert/strict";
import {
  checkExpandedPowerDerivative as check,
  basePowerDerivative as da,
  exponentPowerDerivative as dc,
} from "./expanded-power-derivative.ts";
const sum = [
  "Add",
  ["Power", "x", "y"],
  ["Power", "y", "z"],
  ["Power", "z", "x"],
];
test("an expanded derivative retains the zero-base branches", () => {
  const source = ["Power", sum, 1];
  assert.equal(check(source, "x", ["Add", da, dc]).status, "proven");
  for (const unguarded of [
    ["Add", da, dc[4]],
    ["Add", da[4], dc],
    ["Add", da, da, dc],
  ])
    assert.equal(check(source, "x", unguarded).status, "unchecked");
  assert.equal(check(source, "z", ["Add", da, dc]).status, "unchecked");
});
