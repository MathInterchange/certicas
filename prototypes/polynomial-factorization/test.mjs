import test from "node:test";
import assert from "node:assert/strict";
import {
  factor as factorElement,
  GF,
  parent,
  polynomialRing,
  QQ,
  ZZ,
} from "./factor.ts";
const [Qx] = polynomialRing(QQ, "x");
const factor = (values) => factorElement(Qx.fromCoefficients(values));
import { checkProposal } from "./check.ts";

test("x^6 - 1 splits into two linear and two irreducible quadratic factors", () => {
  const { assessment: a } = factor([-1, 0, 0, 0, 0, 0, 1]);
  assert.equal(a.identity, "proven");
  assert.equal(a.factorization, "complete");
  assert.deepEqual(a.factors.map((f) => f.coefficients.join(",")).sort(), [
    "-1,1",
    "1,-1,1",
    "1,1",
    "1,1,1",
  ]);
  assert.deepEqual(
    a.factors
      .filter((f) => f.coefficients.length === 3)
      .map((f) => f.irreducibility.discriminant),
    ["-3", "-3"],
  );
});

test("rational content, repeated roots and integer precision", () => {
  const a = factor(["1/2", "-1", "1/2"]).assessment;
  assert.equal(a.scalar, "1/2");
  assert.equal(a.factorization, "complete");
  assert.deepEqual(
    a.factors.map((f) => [f.coefficients, f.multiplicity]),
    [[["-1", "1"], 2]],
  );
  assert.equal(
    factor(["-9007199254740993", "9007199254740993"]).assessment.scalar,
    "9007199254740993",
  );
});

test("cubic irreducibility certificate by reduction modulo 2", () => {
  const a = factor([1, 1, 0, 1]).assessment;
  assert.equal(a.factorization, "complete");
  assert.equal(a.factors[0].irreducibility.prime, "2");
});

test("a correct product can leave irreducibility open", () => {
  const a = factor([1, 1, 0, 0, 1]).assessment;
  assert.equal(a.identity, "proven");
  assert.equal(a.factorization, "partial");
  assert.equal(a.factors[0].irreducibility.status, "unchecked");
});

test("an exact quadratic square discriminant detects incomplete proposals", () => {
  for (const [input, proposal] of [
    [
      [1, -2, 1],
      ["Add", ["Power", "x", 2], ["Multiply", -2, "x"], 1],
    ],
    [
      ["-1/4", 0, 1],
      ["Add", ["Square", "x"], ["Rational", -1, 4]],
    ],
  ]) {
    const a = checkProposal(input, proposal);
    assert.equal(a.identity, "proven");
    assert.equal(a.factorization, "partial");
    assert.equal(a.factors[0].irreducibility.status, "reducible");
  }
});

test("false proposal matching at 0 and 1 is refuted at 2", () => {
  const a = checkProposal([0, -1, 1], 0);
  assert.deepEqual(a, {
    identity: "refuted",
    counterexample: { x: "2", before: "2", after: "0" },
  });
});

test("division by a variable preserves the domain obligation", () => {
  assert.equal(checkProposal([1], ["Divide", "x", "x"]).identity, "unchecked");
  assert.equal(checkProposal([1], ["Sin", "x"]).identity, "unchecked");
  assert.equal(checkProposal([1], ["Power", 0, 0]).identity, "unchecked");
  assert.equal(checkProposal([1], ["Power", "x", 65]).identity, "unchecked");
});

test("constants, zero and trailing zero coefficients", () => {
  assert.deepEqual(factor(["-8/10", 0]).assessment, {
    identity: "proven",
    factorization: "complete",
    scalar: "-4/5",
    factors: [],
  });
  assert.equal(factor([0, 0]).assessment.factorization, "undefined");
});

test("invalid or inexact input is rejected", () => {
  for (const input of [[], {}, [1.25], ["1/0"], [9007199254740992], ["x"]]) {
    assert.throws(() => factor(input));
  }
});

test("the base field and generator determine the parent of each factor", () => {
  const [R, t] = polynomialRing(QQ, "t");
  const f = t.pow(6).sub(1);
  const a = factorElement(f);
  assert.equal(parent(t), R);
  assert.equal(parent(a.unit), QQ);
  assert.equal(parent(t).baseRing, QQ);
  assert.equal(parent(polynomialRing(QQ, "t")[1]), R);
  let product = R.constant(a.unit);
  for (const g of a.factors) {
    assert.equal(parent(g.factor), R);
    product = product.mul(g.factor.pow(g.multiplicity));
  }
  assert(product.equals(f));
});

test("changing the field changes the factorization of t^2 + 1", () => {
  const [R, t] = polynomialRing(GF(5), "t");
  const f = t.pow(2).add(1);
  const a = factorElement(f);
  assert.equal(a.assessment.factorization, "complete");
  assert.deepEqual(
    a.factors.map((g) => g.factor.coefficients),
    [
      ["3", "1"],
      ["2", "1"],
    ],
  );
  assert(a.factors[0].factor.mul(a.factors[1].factor).equals(f));
  const [S, u] = polynomialRing(QQ, "t");
  assert.equal(factorElement(u.pow(2).add(1)).factors.length, 1);
  assert.throws(() => t.add(u), /parents/);
  assert.throws(() => R.constant(S.baseRing.element(1)), /parents/);
  assert.throws(() => t.mul(polynomialRing(GF(5), "z")[1]), /parents/);
});

test("exact scalar arithmetic respects the parent domain", () => {
  assert.equal(QQ.element(2).div(3).toString(), "2/3");
  assert.equal(GF(5).element(2).div(3).toString(), "4");
  assert.throws(() => GF(5).element("1/5"), /vanishes/);
  assert.throws(() => GF(9), /prime/);
  assert.throws(() => ZZ.element(2).div(3), /integer/);
  const [R, n] = polynomialRing(ZZ, "n");
  assert(
    n
      .add(1)
      .mul(n.sub(1))
      .equals(R.fromCoefficients([-1n, 0, 1])),
  );
  assert.throws(() => factorElement(n), /over ZZ/);
  assert.throws(() => factorElement([1, 1]), /element/);
});

test("finite-field multiplicity, unchecked quartic, units and zero", () => {
  const [R, t] = polynomialRing(GF(2), "t");
  const a = factorElement(t.pow(4).add(1));
  assert.equal(a.factors[0].multiplicity, 4);
  assert.equal(
    factorElement(t.pow(4).add(t).add(1)).assessment.factorization,
    "partial",
  );
  assert.equal(
    factorElement(t.pow(3).add(t).add(1)).assessment.factorization,
    "complete",
  );
  assert.equal(factorElement(R.constant(1)).unit.toString(), "1");
  assert.equal(
    factorElement(R.constant(0)).assessment.factorization,
    "undefined",
  );
});

test("all 53 monic polynomials of degrees 1–3 over GF(2) and GF(3)", () => {
  let cases = 0;
  for (const p of [2, 3]) {
    const [R] = polynomialRing(GF(p), "t");
    for (let degree = 1; degree <= 3; degree++) {
      for (let seed = 0; seed < p ** degree; seed++) {
        const input = Array.from(
          { length: degree },
          (_, i) => Math.floor(seed / p ** i) % p,
        );
        const f = R.fromCoefficients([...input, 1]);
        const a = factorElement(f);
        assert.equal(a.assessment.factorization, "complete");
        let product = R.constant(a.unit);
        for (const { factor: g, multiplicity } of a.factors) {
          const coefficients = g.coefficients.map(Number);
          if (coefficients.length > 2) {
            for (let x = 0; x < p; x++) {
              const value = coefficients.reduce(
                (sum, c, i) => sum + c * x ** i,
                0,
              );
              assert.notEqual(value % p, 0);
            }
          }
          product = product.mul(g.pow(multiplicity));
        }
        assert(product.equals(f));
        cases++;
      }
    }
  }
  assert.equal(cases, 53);
});
