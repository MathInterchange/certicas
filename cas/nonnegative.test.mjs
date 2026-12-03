import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => structuredClone(eRequests.find((v) => v.index === i).source);
test("SOS certification reconstructs the original polynomial with positive weights", () => {
  const a = src(102),
    s = checkedRequest(a),
    proof = s.assess("True").artifact;
  assert.equal(proof.method, "sum_of_squares");
  assert.equal(proof.squares.length, 2);
  assert.equal(proof.residual, 0);
  assert.equal(s.assess("False").status, "unchecked");
  const body = a.command[2][2];
  body[1] = ["Subtract", body[1], 1];
  assert.equal(checkedRequest(a), undefined);
  a.command = [
    "ForAll",
    ["Element", "t", "RealNumbers"],
    [
      "GreaterEqual",
      ["Add", ["Multiply", 2, ["Square", "t"]], ["Multiply", 2, "t"], 1],
      0,
    ],
  ];
  assert.equal(checkedRequest(a).assess(true).artifact.squares.length, 2);
});
test("the Motzkin AM–GM witness preserves exponents, coefficients and proof-form requirements", () => {
  const a = src(103),
    s = checkedRequest(a),
    proof = s.assess(s.value).artifact;
  assert.equal(proof.method, "three_term_am_gm");
  assert.equal(proof.cubeOfAmGmCoefficient, "27");
  assert.equal(
    checkedRequest({
      ...a,
      requiredForm: "nonnegativity proof by sums of squares",
    }),
    undefined,
  );
  a.command[2][2][1][3][1] = -4;
  assert.equal(checkedRequest(a), undefined);
  a.command[2][2][1][3][1] = -2;
  assert.equal(
    checkedRequest(a).assess("True").artifact.cubeOfRequiredCoefficient,
    "8",
  );
  a.command[1][2] = "ComplexNumbers";
  assert.equal(checkedRequest(a), undefined);
});
