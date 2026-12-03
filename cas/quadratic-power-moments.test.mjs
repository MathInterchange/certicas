import test from "node:test";
import assert from "node:assert/strict";
import { quadraticPowerMoments } from "./quadratic-power-moments.ts";
test("quadratic powers retain the positive chart, affine degeneracies and logarithmic resonance", () => {
  const f = [
    "Multiply",
    ["Add", "d", "x"],
    [
      "Power",
      ["Add", "c", ["Multiply", "x", ["Add", "b", ["Multiply", "a", "x"]]]],
      "p",
    ],
  ];
  const p = quadraticPowerMoments(f, ["a", "b", "c", "d", "p"]);
  assert.ok(p);
  assert.ok(JSON.stringify(p.value()).includes('"Ln"'));
  assert.equal(p.assess(0).status, "unchecked");
  assert.equal(p.assess(p.value()).artifact.polynomialDegree, 1);
});
