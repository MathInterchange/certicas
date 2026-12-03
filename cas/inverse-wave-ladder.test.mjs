import test from "node:test";
import assert from "node:assert/strict";
import { inverseWaveLadder } from "./inverse-wave-ladder.ts";
test("weighted angle ladder binds both its principal branch and its degree", () => {
  for (const [outer, inner] of [
    ["Arctan", "Tanh"],
    ["Arctan", "Coth"],
    ["Arctanh", "Tan"],
  ]) {
    const a = [outer, [inner, ["Multiply", "b", "x"]]],
      s = inverseWaveLadder(["Multiply", ["Power", "x", "m"], a], ["b", "m"]);
    assert.equal(s.assess(s.value()).status, "proven");
    assert.equal(s.assess(a).status, "unchecked");
    assert.ok(
      s.premises.some((p) => p.expression.source.text.includes('"Integers"')),
    );
  }
  assert.equal(inverseWaveLadder(["Arctan", ["Tan", "x"]], []), undefined);
});
