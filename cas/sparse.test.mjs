import test from "node:test";
import assert from "node:assert/strict";
import { factor, SparseRing } from "./factor.ts";
import { checkSparseFactorization } from "./sparse-factor.ts";
const receipt = {
  id: "student",
  engine: "student",
  version: "1",
  command: "submit",
  representation: "sparse coefficients",
};
test("sixth powers factor with both monomial orders, renamed coordinates and exact scalar content", async () => {
  for (const order of ["lex", "grevlex"]) {
    const r = new SparseRing(["beta", "alpha"], order),
      x = r.generator("alpha"),
      y = r.generator("beta");
    const f = x.pow(6).sub(y.pow(6)).scale([-2n, 3n]);
    const result = await factor(f);
    assert.equal(result.trace.summary.status, "valid");
    assert.equal(result.value.factors.length, 4);
    let product = r.constant(result.value.unit);
    for (const g of result.value.factors)
      product = product.mul(r.fromTerms(g.factor.terms).pow(g.multiplicity));
    assert(product.equals(f));
  }
});
test("exponent order, domain equality and exact division are explicit", () => {
  for (const order of ["lex", "grevlex"]) {
    const r = new SparseRing(["a", "b"], order),
      a = r.generator("a"),
      b = r.generator("b");
    const f = a.add(b.pow(2));
    assert.deepEqual(f.terms[0][0], order === "lex" ? [1, 0] : [0, 2]);
    assert(f.mul(a).quotient(f).equals(a));
    assert.equal(a.quotient(f), undefined);
    assert.throws(() => f.add(new SparseRing(["a", "b"], order).constant(1)));
  }
});
test("a false product and an unknown irreducibility cannot receive a proof", async () => {
  const r = new SparseRing(["x", "y"], "lex"),
    x = r.generator("x"),
    y = r.generator("y");
  const f = x.pow(2).sub(y.pow(2));
  const wrong = await checkSparseFactorization(
    f,
    [1n, 1n],
    [{ factor: x.sub(y), multiplicity: 2 }],
    null,
    receipt,
  );
  assert.equal(wrong.trace.summary.status, "refuted");
  const { point } = wrong.trace.steps[0].assessment.evidence;
  const a = BigInt(point.x.numerator),
    b = BigInt(point.y.numerator);
  assert.notEqual(a * a - b * b, (a - b) ** 2n);
  const quartic = x.pow(4).add(x).add(r.constant(2));
  const certified = await factor(quartic);
  assert.equal(certified.trace.summary.status, "valid");
  assert.match(certified.value.factors[0].proof, /specialization.*modulo/);
  const lostLeadingCoefficient = y.mul(quartic);
  const incomplete = await checkSparseFactorization(
    lostLeadingCoefficient,
    [1n, 1n],
    [{ factor: lostLeadingCoefficient, multiplicity: 1 }],
    null,
    receipt,
  );
  assert.equal(incomplete.trace.summary.status, "incomplete");
  const open = await factor(
    x
      .pow(2)
      .add(x)
      .add(r.constant(2))
      .mul(x.pow(2).add(r.constant(3))),
  );
  assert.equal(open.trace.summary.status, "incomplete");
});
test("a holdout with altered multiplicities is recovered from expanded terms", async () => {
  const r = new SparseRing(["u", "v"], "grevlex"),
    u = r.generator("u"),
    v = r.generator("v");
  const expected = u
    .sub(v)
    .pow(3)
    .mul(u.mul(v).add(r.constant(1)).pow(2));
  const f = r.fromTerms(expected.toJSON().terms);
  const ans = await factor(f);
  assert.equal(ans.trace.summary.status, "valid");
  assert.deepEqual(ans.value.factors.map((g) => g.multiplicity).sort(), [2, 3]);
  assert.equal(
    (await factor(r.constant(0))).trace.summary.status,
    "incomplete",
  );
});
