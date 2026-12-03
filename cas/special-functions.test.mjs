import test from "node:test";
import assert from "node:assert/strict";
import { encloseSpecial } from "./special-interval.ts";
import { specialDerivative } from "./special-derivative.ts";

test("intervals contain independent identities for Legendre, pFq and trigamma", () => {
  const inside = ([lo, hi], x) => assert.ok(lo <= x && x <= hi);
  for (const head of ["EllipticF", "EllipticE"])
    inside(
      encloseSpecial({ head, amplitude: [-0.5, -0.5], parameter: [0, 0] }),
      -0.5,
    );
  inside(
    encloseSpecial({
      head: "HypergeometricPFQ",
      numerator: [[1, 1]],
      denominator: [],
      argument: [0.25, 0.25],
    }),
    4 / 3,
  );
  inside(
    encloseSpecial({ head: "Polygamma", order: 1, argument: [1, 1] }),
    Math.PI ** 2 / 6,
  );
  assert.throws(() =>
    encloseSpecial({ head: "Polygamma", order: 1, argument: [-1, 1] }),
  );
});
test("derivative rules require constant parameters and a matching candidate", () => {
  for (const f of [
    ["EllipticF", "x", ["Divide", 1, 2]],
    ["EllipticE", "x", 0],
    ["Polygamma", 2, "x"],
    ["HypergeometricPFQ", ["List", 1], ["List", 2], "x"],
    [
      "RootSum",
      ["List", 1, 0, 1],
      ["Function", ["Ln", ["Subtract", "x", "r"]], "r"],
    ],
  ]) {
    const study = specialDerivative(["D", f, "x"]);
    assert.equal(study.assess(study.value).status, "proven");
    assert.equal(study.assess(0).status, "unchecked");
  }
  assert.equal(
    specialDerivative(["D", ["EllipticF", "x", "x"], "x"]),
    undefined,
  );
  assert.equal(
    specialDerivative([
      "D",
      ["RootSum", ["List", 0, 0, 1], ["Function", "x", "r"]],
      "x",
    ]),
    undefined,
  );
});

test("a caller cannot alter the accepted derivative by editing the proposal", () => {
  const study = specialDerivative(["D", ["Polygamma", 1, "x"], "x"]);
  study.value[1] = 9;
  assert.equal(study.assess(study.value).status, "unchecked");
});

test("real root sums require a complete isolation and preserve logarithm branches", async () => {
  const { encloseRootSum } = await import("./special-interval.ts");
  const sum = [
    "RootSum",
    ["List", -2, 0, 1],
    ["Function", ["Ln", ["Subtract", "x", "r"]], "r"],
  ];
  const roots = [
    [-2, -1],
    [1, 2],
  ];
  const [lo, hi] = encloseRootSum(sum, roots, { x: [4, 4] });
  assert.ok(lo <= Math.log(14) && Math.log(14) <= hi && hi - lo < 1e-11);
  assert.throws(() => encloseRootSum(sum, roots, { x: [1, 1] }));
  assert.throws(() => encloseRootSum(sum, [roots[0], roots[0]], { x: [4, 4] }));
});
