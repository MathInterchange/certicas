import test from "node:test";
import assert from "node:assert/strict";
import { polynomialGeometricSum, sumPolynomialGeometric } from "./summation.ts";

test("a finite sum is fixed by its difference and value at zero", async () => {
  const request = { index: "k", upper: "n", coefficients: [0, 0, 1], ratio: 1 };
  const p = polynomialGeometricSum(request);
  const formula = [
    "Divide",
    [
      "Multiply",
      "n",
      ["Multiply", ["Add", "n", 1], ["Add", ["Multiply", 2, "n"], 1]],
    ],
    6,
  ];
  assert.equal(p.assess(formula).status, "proven");
  const shifted = p.assess(["Add", formula, 1]);
  assert.deepEqual(shifted.point, { n: { numerator: "0", denominator: "1" } });
  assert.equal(p.assess(["Multiply", formula, 2]).point.n.numerator, "1");
  const result = await sumPolynomialGeometric(request);
  assert.deepEqual(result.trace.summary.used, ["nonnegative-upper"]);
  assert.deepEqual(result.trace.context.received[0].premises, [
    "nonnegative-upper",
  ]);
});

test("the geometric tail is checked from an exact polynomial witness", () => {
  const r = {
    index: "k",
    upper: "PositiveInfinity",
    coefficients: [3, 1],
    ratio: "1/3",
  };
  const sum = polynomialGeometricSum(r);
  assert.deepEqual(sum.value, ["Divide", 9, 4]);
  assert.equal(sum.assess(sum.value).status, "proven");
  assert.notEqual(sum.assess(2).status, "proven");
  assert.throws(() => polynomialGeometricSum({ ...r, ratio: 1 }));
  assert.throws(() => polynomialGeometricSum({ ...r, ratio: "4/3" }));
  const finite = polynomialGeometricSum({ ...r, ratio: 2, upper: "n" });
  assert.equal(finite.assess(finite.value).status, "proven");
  assert.notEqual(finite.assess(["Power", "Geometric", "n"]).status, "proven");
  assert.throws(() => polynomialGeometricSum({ ...r, upper: "k" }));
});
