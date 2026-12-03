import test from "node:test";
import assert from "node:assert/strict";
import { hermiteRational, normalizeFraction } from "./hermite-rational.ts";
import {
  gcdPoly,
  coefficients as Q,
} from "../prototypes/polynomial-factorization/polynomial.ts";
test("cancel content and common factors before squarefree reduction", () => {
  assert.deepEqual(normalizeFraction(Q([0, -4, -4]), Q([0, -6, -6])), [
    Q(["2/3"]),
    Q([1]),
  ]);
  assert.deepEqual(gcdPoly(Q([0]), Q([0])), Q([0]));
  assert.throws(() => normalizeFraction(Q([1]), Q([0])), RangeError);
  const h = hermiteRational(Q([0, 2, 1]), Q([0, 0, 1]));
  assert.deepEqual(h.artifact.polynomialPart, ["0", "1"]);
  assert.deepEqual(h.artifact.logarithms, [
    { factor: ["0", "1"], residue: "2" },
  ]);
});
test("Hermite splits a repeated pole and Rothstein–Trager groups equal residues", () => {
  // 1/t² + (2t+1)/(t²+t-2); the two distinct simple poles share residue one.
  const h = hermiteRational(Q([-2, 1, 2, 2]), Q([0, 0, -2, 1, 1]));
  assert.deepEqual(h.artifact.hermiteNumerator, ["-1"]);
  assert.deepEqual(h.artifact.repeatedPart, ["0", "1"]);
  assert.ok(
    h.artifact.logarithms.some(
      (g) => g.residue === "1" && g.factor.join(",") === "-2,1,1",
    ),
  );
});
test("real quadratics distinguish circular and logarithmic residues", () => {
  for (const [d, discriminant, op] of [
    [[1, 0, 1], "-4", "Arctan"],
    [[-2, 0, 1], "8", "Ln"],
  ]) {
    const h = hermiteRational(Q([1]), Q(d));
    assert.equal(h.artifact.algebraicResidues.discriminant, discriminant);
    assert.ok(JSON.stringify(h.value).includes(op));
  }
});
