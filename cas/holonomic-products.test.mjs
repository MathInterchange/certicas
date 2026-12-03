import test from "node:test";
import assert from "node:assert/strict";
import { gaussianErrorPrimitive } from "./gaussian-error-primitive.ts";
import { dilogLogProduct } from "./dilog-log-products.ts";
import { polynomialEuler } from "./polynomial-euler.ts";
import { integrate } from "./integrate.ts";

test("the Gaussian system binds the weight, affine error function and initial values", async () => {
  const f = ["Multiply", ["Erfc", ["Add", "x", 1]], ["Exp", ["Power", "x", 2]]];
  const s = gaussianErrorPrimitive(f, []);
  const answer = await integrate(f);
  assert.deepEqual(answer.value, s.value());
  assert.equal(s.assess(answer.value).status, "proven");
  const changed = structuredClone(answer.value);
  changed[6] = 0;
  assert.equal(s.assess(changed).status, "unchecked");
  assert.equal(
    gaussianErrorPrimitive(["Multiply", ["Erf", 0], ["Erf", "x"]], []),
    undefined,
  );
});

test("dilogarithm shuffles consume exactly one dilogarithm factor", async () => {
  const z = ["Multiply", 2, "x"],
    li = ["PolyLog", 2, z],
    log = ["Ln", ["Subtract", 1, z]];
  const f = ["Divide", ["Multiply", li, log], "x"];
  const s = dilogLogProduct(f, []);
  assert.deepEqual((await integrate(f)).value, s.value());
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(0).status, "unchecked");
  assert.equal(dilogLogProduct(["Multiply", li, li, log], []), undefined);
});

test("the two logarithms of an inverse function require compatible principal branches", () => {
  assert.equal(polynomialEuler(["Arctanh", ["Add", 2, "x"]], []), undefined);
});
