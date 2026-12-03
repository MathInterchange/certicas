import test from "node:test";
import assert from "node:assert/strict";
import { legendreReduction } from "./legendre-reductions.ts";
import { fresnelProduct } from "./fresnel-product.ts";
test("phase matching checks both frequencies and the candidate", () => {
  const phase = ["Add", "a", ["Multiply", "b", "x"]],
    angle = ["Multiply", 2, phase];
  const input = [
    "Multiply",
    ["Power", ["Sin", phase], 2],
    ["Power", ["Sin", angle], ["Divide", 7, 2]],
  ];
  const result = legendreReduction(input, ["a", "b"]);
  assert.equal(result.assess(result.value()).status, "proven");
  assert.equal(result.assess(0).status, "unchecked");
  angle[1] = 3;
  assert.equal(legendreReduction(input, ["a", "b"]), undefined);
});
test("Fresnel product requires the phase of its exact derivative", () => {
  const s = ["Multiply", "b", "x"],
    phase = ["Divide", ["Multiply", "Pi", ["Power", s, 2]], 2];
  const input = [
    "Multiply",
    ["Multiply", ["Power", "x", 6], ["Cos", phase]],
    ["FresnelC", s],
  ];
  const study = fresnelProduct(input, ["b"]);
  assert.equal(study.assess(study.value()).status, "proven");
  assert.equal(study.assess(42).status, "unchecked");
  phase[2] = 3;
  assert.equal(fresnelProduct(input, ["b"]), undefined);
});
