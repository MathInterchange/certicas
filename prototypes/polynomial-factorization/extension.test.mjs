import test from "node:test";
import assert from "node:assert/strict";
import {
  factor,
  GF,
  parent,
  polynomialRing,
  quadraticExtension,
  QQ,
  ZZ,
} from "./factor.ts";

function extension(base, coefficients, symbol) {
  const [R] = polynomialRing(base, "u");
  return quadraticExtension(R.fromCoefficients(coefficients), symbol);
}

function checked(f) {
  const result = factor(f);
  assert.equal(result.assessment.identity, "proven");
  let product = parent(f).constant(result.unit);
  for (const { factor: g, multiplicity } of result.factors) {
    assert.equal(parent(g), parent(f));
    product = product.mul(g.pow(multiplicity));
  }
  assert(product.equals(f));
  return result;
}

test("field constructors check irreducibility and cache equivalent presentations", () => {
  const [K, i] = extension(QQ, [1, 0, 1], "i");
  assert.equal(parent(i), K);
  assert.equal(extension(QQ, [2, 0, 2], "i")[0], K);
  assert.equal(K.extension.base, QQ);
  assert(i.mul(i).equals(-1));
  for (const [base, modulus] of [
    [QQ, [0, 0, 1]],
    [QQ, [-1, 0, 1]],
    [GF(2), [1, 0, 1]],
    [GF(3), [-1, 0, 1]],
  ]) {
    assert.throws(() => extension(base, modulus, "a"), /Reducible/);
  }
  assert.throws(() => extension(ZZ, [1, 0, 1], "a"), /over QQ or a prime/);
  assert.throws(() => extension(QQ, [1, 0, 0, 1], "a"), /quadratic/);
  assert.throws(() => extension(K, [1, 0, 1], "a"), /over QQ or a prime/);
  assert.throws(() => i.div(0), /denominator/i);
  const [other] = extension(QQ, [-2, 0, 1], "i");
  assert.throws(() => other.element(i), /parents/);
});

test("x²+1 splits in Q(i) and stays irreducible in Q(sqrt(2))", () => {
  const [K, i] = extension(QQ, [1, 0, 1], "i");
  const [, x] = polynomialRing(K, "x");
  const split = checked(x.pow(2).add(1));
  assert.equal(split.assessment.factorization, "complete");
  assert(split.factors.some((g) => g.factor.equals(x.add(i))));
  assert(split.factors.some((g) => g.factor.equals(x.sub(i))));
  const [L, r] = extension(QQ, [-2, 0, 1], "r");
  const [, y] = polynomialRing(L, "x");
  assert.equal(
    checked(y.pow(2).add(1)).factors[0].factor.equals(y.pow(2).add(1)),
    true,
  );
  assert.equal(checked(y.pow(2).add(1)).assessment.factorization, "complete");
  assert(
    checked(y.pow(2).sub(2)).factors.some((g) => g.factor.equals(y.sub(r))),
  );
  assert.equal(checked(y.pow(3).add(1)).assessment.factorization, "partial");
});

test("arithmetic, square roots and repeated factors in a nontrivial basis", () => {
  const [K, g] = extension(QQ, ["1/2", "1/2", 1], "g");
  const [R, x] = polynomialRing(K, "x");
  assert(g.mul(g).add(g.div(2)).add("1/2").equals(0));
  for (const a of [-3, 0, 2])
    for (const b of [-2, 1, 4]) {
      const z = g.mul(b).add(a);
      assert(z.mul(z.add(1)).div(z).equals(z.add(1)));
      const f = x.pow(2).sub(z.mul(z)).mul(z);
      const answer = checked(f);
      assert.equal(answer.assessment.factorization, "complete");
      assert.equal(answer.factors.length, 2);
      assert(answer.unit.equals(z));
      assert(answer.factors.some((part) => part.factor.equals(x.sub(z))));
    }
  const repeated = checked(x.sub(g).pow(2));
  assert.equal(repeated.factors[0].multiplicity, 2);
  assert.deepEqual(JSON.parse(JSON.stringify(repeated)).coefficientField, {
    base: "QQ",
    generator: "g",
    modulus: ["1/2", "1/2", "1"],
  });
  assert(R.fromCoefficients(x.sub(g).coefficients).equals(x.sub(g)));
  assert.equal(factor(R.constant(0)).assessment.factorization, "undefined");
});

test("a square rational norm alone does not prove a square in Q(i)", () => {
  const [K, i] = extension(QQ, [1, 0, 1], "i");
  const [, x] = polynomialRing(K, "x");
  const f = x.pow(2).sub(i.mul(8).add(6));
  const a = checked(f);
  assert.equal(a.assessment.factorization, "complete");
  assert.equal(a.factors.length, 1);
});

test("all 84 monic linear, quadratic and cubic polynomials over F4", () => {
  const [K, a] = extension(GF(2), [1, 1, 1], "a");
  const [R, x] = polynomialRing(K, "x");
  const elements = [K.element(0), K.element(1), a, a.add(1)];
  assert(a.mul(a).equals(a.add(1)));
  const split = checked(x.pow(2).add(x).add(1));
  assert(split.factors.some((g) => g.factor.equals(x.sub(a))));
  assert(split.factors.some((g) => g.factor.equals(x.sub(a.add(1)))));
  const irreducible = [0, 0, 0, 0];
  // Independent 2-bit arithmetic in F2[A]/(A²+A+1).
  function mulBits(u, v) {
    let raw = (v & 1 ? u : 0) ^ (v & 2 ? u << 1 : 0);
    if (raw & 4) raw ^= 7;
    return raw;
  }
  for (let d = 1; d <= 3; d++)
    for (let seed = 0; seed < 4 ** d; seed++) {
      const digits = Array.from({ length: d }, (_, i) => (seed >> (2 * i)) & 3);
      const f = R.fromCoefficients([...digits.map((v) => elements[v]), 1]);
      const answer = checked(f);
      assert.equal(answer.assessment.factorization, "complete");
      const roots = [0, 1, 2, 3].filter(
        (r) => digits.reduceRight((acc, c) => mulBits(acc, r) ^ c, 1) === 0,
      );
      const reported = answer.factors.filter(
        (g) => g.factor.coefficients.length === 2,
      );
      assert.deepEqual(
        roots,
        elements.flatMap((e, index) =>
          reported.some((g) => g.factor.equals(x.sub(e))) ? [index] : [],
        ),
      );
      if (answer.factors.length === 1 && answer.factors[0].multiplicity === 1)
        irreducible[d]++;
    }
  assert.deepEqual(irreducible, [0, 4, 6, 20]);
  assert.equal(checked(x.add(a).pow(4)).factors[0].multiplicity, 4);
  assert.equal(
    checked(x.pow(4).add(x).add(a)).assessment.factorization,
    "partial",
  );
});

test("division and non-monic products over F9", () => {
  const [K, a] = extension(GF(3), [1, 0, 1], "a");
  const [, x] = polynomialRing(K, "x");
  for (let u = 0; u < 3; u++)
    for (let v = 0; v < 3; v++) {
      const z = a.mul(u).add(v);
      if (!z.equals(0)) assert(K.element(1).div(z).mul(z).equals(1));
    }
  const result = checked(x.sub(a).pow(3).mul(a));
  assert.equal(result.factors[0].multiplicity, 3);
  assert(result.unit.equals(a));
});

test("even quartics split over the declared extension with repeated roots grouped", () => {
  const [, t] = polynomialRing(QQ, "t");
  const [K] = quadraticExtension(t.pow(2).sub(2), "s");
  const [, x] = polynomialRing(K, "x");
  const split = checked(x.pow(4).add(1));
  assert.equal(split.assessment.factorization, "complete");
  assert.equal(split.factors.length, 2);
  for (const q of split.assessment.factors)
    assert.equal(
      q.irreducibility.method,
      "nonsquare discriminant in quadratic field",
    );
  const repeated = checked(x.pow(2).sub(2).pow(2));
  assert.deepEqual(
    repeated.factors.map((t) => t.multiplicity),
    [2, 2],
  );
  const irreducible = checked(x.pow(4).add(3));
  assert.equal(irreducible.assessment.factorization, "complete");
  assert.equal(irreducible.factors.length, 1);
});
