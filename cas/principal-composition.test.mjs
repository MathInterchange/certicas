import test from "node:test";
import assert from "node:assert/strict";
import { principalComposition } from "./principal-composition.ts";
test("arctangent retains each winding number on its open strip", () => {
  const value = ["Arctan", ["Tan", ["Add", "a", ["Multiply", "b", "x"]]]];
  const p = principalComposition(
    ["Multiply", ["Power", "x", "m"], value],
    ["a", "b", "m"],
  );
  assert.ok(JSON.stringify(p.value()).includes("Floor"));
  assert.equal(p.assess(p.value()).status, "proven");
  assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
});
