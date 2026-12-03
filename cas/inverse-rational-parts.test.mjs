import test from "node:test";
import assert from "node:assert/strict";
import { inverseRationalParts } from "./inverse-rational-parts.ts";
test("reciprocal inverse functions retain the sign on both real components", () => {
  const f = ["Multiply", "x", ["Arccsc", "x"]];
  const p = inverseRationalParts(f, []);
  assert.ok(p);
  const verdict = p.assess(p.value());
  assert.deepEqual(verdict.artifact.componentMultiplier, [
    "Multiply",
    -1,
    ["Divide", "x", ["Sqrt", ["Power", "x", 2]]],
  ]);
  assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
  assert.equal(
    inverseRationalParts(["Divide", ["Arcsec", "x"], "x"], []),
    undefined,
  );
});
