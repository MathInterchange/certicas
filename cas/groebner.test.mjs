import test from "node:test";
import assert from "node:assert/strict";
import { guidedBasis, rationalGuidedBasis } from "./graded-basis.ts";
import {
  parseIdealPolynomial,
  printPolynomial,
  changeBasisOrder,
  proposeGroebner,
  proposeModularGuidedBasis,
  verifyGroebner,
  groebnerBenchmark,
} from "./groebner.ts";
const ideal = (polynomials, characteristic = 0) => ({
  order: "grevlex",
  variables: ["x", "y"],
  characteristic,
  polynomials,
});
test("Buchberger witnesses reverse inclusion and verifies all critical pairs independently", () => {
  const s = ideal(["x^2 - y", "x*y - 1"]),
    proposal = proposeGroebner(s);
  assert.ok(proposal.pairs.length);
  assert.deepEqual(
    new Set(proposal.basis),
    new Set(["x^2 - y", "x*y - 1", "y^2 - x"]),
  );
  const a = verifyGroebner(s, proposal);
  assert.equal(a.status, "proven");
  assert.equal(a.artifact.nontrivialCriticalPairs, 2);
  assert.equal(groebnerBenchmark(s, proposal), "verified");
  const bad = { basis: ["1"], pairs: proposal.pairs };
  assert.equal(groebnerBenchmark(s, bad), "verified");
  assert.equal(verifyGroebner(s, bad).open[0], "basis_in_original_ideal");
  assert.equal(
    verifyGroebner(s, { basis: s.polynomials, pairs: [] }).open[0],
    "buchberger_criterion",
  );
  assert.equal(
    verifyGroebner(s, { basis: ["x^2 - y"], pairs: [] }).open[0],
    "original_ideal_in_basis",
  );
  assert.equal(
    verifyGroebner(s, { basis: proposal.basis, pairs: [[0, 90]] }).status,
    "unchecked",
  );
});
test("characteristic and variable order bind the leading monomials and answer", () => {
  const s = ideal(["2*x - y", "y - 1"]),
    q = proposeGroebner(s);
  assert.equal(verifyGroebner(s, q).status, "proven");
  assert.equal(
    verifyGroebner({ ...s, characteristic: 2 }, q).status,
    "unchecked",
  );
  const m = ideal(["x + y"], 5),
    rev = { ...m, variables: ["y", "x"] };
  const b = proposeGroebner(m);
  assert.equal(verifyGroebner(m, b).status, "proven");
  const c = ideal(["x + 2*y"], 5);
  assert.equal(
    verifyGroebner({ ...c, variables: rev.variables }, proposeGroebner(c))
      .status,
    "unchecked",
  );
  const finite = proposeGroebner({ ...s, characteristic: 2 });
  assert.deepEqual(finite.basis, ["1"]);
});
test("exact rationals, zero ideal, nonsystems, and bounded work", () => {
  for (const p of [0, 1073741827]) {
    const s = ideal(["9007199254740993//5*x + 1"], p),
      result = proposeGroebner(s);
    assert.equal(verifyGroebner(s, result).status, "proven");
    assert.equal(groebnerBenchmark(s, result), "verified");
  }
  const empty = ideal(["0"]),
    proof = proposeGroebner(empty);
  assert.deepEqual(proof.basis, []);
  assert.equal(verifyGroebner(empty, proof).status, "proven");
  assert.equal(groebnerBenchmark(empty, proof), "unsolved");
  for (const s of [
    ideal(["x^2 z"]),
    ideal(["1//5*x"], 5),
    ideal(["x"], 6),
    { ...ideal(["x"]), order: "lex" },
  ])
    assert.throws(() => proposeGroebner(s), RangeError);
  const s = ideal(["x*y-1", "x^2-y"]);
  assert.throws(() => proposeGroebner(s, 3), /budget/);
  assert.equal(
    verifyGroebner(s, { basis: ["x", "0"], pairs: [] }).status,
    "unchecked",
  );
});

test("the chain criterion does not discharge a pair with an unresolved link", () => {
  const source = ideal(["x*y-1", "y^2-x", "x^2-y"]);
  const valid = proposeGroebner(source);
  assert.equal(verifyGroebner(source, valid).status, "proven");
  const other = ideal(["x*y-1", "y^2-x"]);
  assert.equal(
    verifyGroebner(other, { basis: other.polynomials, pairs: [] }).open[0],
    "buchberger_criterion",
  );
});

test("a modular pair schedule needs an exact rational ideal certificate", () => {
  const system = ideal(["x^2-y", "x*y-1"]);
  const lifted = proposeModularGuidedBasis(system);
  assert.deepEqual(lifted.basis, proposeGroebner(system).basis);
  assert.equal(verifyGroebner(system, lifted).status, "proven");
  assert.ok(lifted.learning.guideTermBudget > 0);
  // Reduction modulo the learning prime kills the first generator.
  assert.throws(
    () =>
      proposeModularGuidedBasis(
        ideal(["1073741827*x^2-1073741827*y", "x*y-1"]),
      ),
    /verification|lift/,
  );
  assert.throws(() => proposeModularGuidedBasis(ideal(["x"], 3)), /rational/);
});

test("unit-product chart proves reverse inclusion only for the certified dimension and symmetry", () => {
  const source = ideal(["x+y", "x*y-1"]);
  const output = {
    basis: proposeGroebner(source).basis,
    pairs: [],
    unitProductChart: true,
  };
  const verified = verifyGroebner(source, output);
  assert.equal(verified.status, "proven");
  assert.equal(verified.artifact.dimensionWitness.dimension, 2);
  assert.equal(
    verifyGroebner(source, { ...output, basis: ["1"] }).status,
    "unchecked",
  );
  assert.equal(
    verifyGroebner(ideal(["x+2*y", "x*y-1"]), output).status,
    "unchecked",
  );
  assert.equal(
    verifyGroebner(ideal(["x+y", "x*y"]), output).status,
    "unchecked",
  );
});

test("FGLM transports a finite staircase back to the requested variable priority", async () => {
  const { changeBasisOrder } = await import("./groebner.ts");
  const s = ideal(["x^2-y", "x*y-1"], 101),
    t = { ...s, variables: ["y", "x"] };
  const u = proposeGroebner(s),
    v = changeBasisOrder(s, u, t.variables);
  assert.equal(v.dimension, 3);
  assert.equal(
    verifyGroebner(t, { basis: v.basis, pairs: proposeGroebner(t).pairs })
      .status,
    "proven",
  );
  assert.throws(() => changeBasisOrder(s, u, ["x", "x"]));
  assert.throws(
    () =>
      changeBasisOrder(
        ideal(["x*y"], 101),
        { basis: ["x*y"], pairs: [] },
        t.variables,
      ),
    /dimension/,
  );
});

test("change of order over Q certifies membership and the target staircase independently", () => {
  const ideal = {
    variables: ["x", "t"],
    polynomials: ["x^2-2", "2*t-x"],
    characteristic: 0,
    order: "grevlex",
  };
  const alternate = { ...ideal, variables: ["t", "x"] };
  const result = changeBasisOrder(
    alternate,
    proposeGroebner(alternate),
    ideal.variables,
  );
  const witness = {
    basis: result.basis,
    pairs: [],
    quotientOrder: alternate.variables,
  };
  assert.equal(verifyGroebner(ideal, witness).status, "proven");
  for (const patch of [
    { basis: ["x-2*t", "t^2-1"] },
    { basis: ["1"] },
    { quotientOrder: ["x", "x"] },
    { quotientOrder: ["z", "x"] },
  ])
    assert.equal(
      verifyGroebner(ideal, { ...witness, ...patch }).status,
      "unchecked",
    );
});

test("the reciprocal-factor quotient checks both the source and a changed relation", async () => {
  const { ecoEquations, ecoPrime } = await import("./eco-quotient.ts");
  const variables = Array.from({ length: 10 }, (_, i) => "x" + i);
  const s = {
    variables,
    characteristic: ecoPrime,
    polynomials: ecoEquations(variables),
    order: "grevlex",
  };
  const basis = proposeGroebner(s);
  assert.equal(verifyGroebner(s, basis).status, "proven");
  assert.equal(
    verifyGroebner(s, {
      ...basis,
      basis: basis.basis.map((v, i) => (i === 0 ? v + " + 1" : v)),
    }).status,
    "unchecked",
  );
  assert.equal(
    verifyGroebner(
      { ...s, polynomials: [...s.polynomials.slice(0, -1), "x0"] },
      basis,
    ).status,
    "unchecked",
  );
  assert.throws(() => proposeGroebner(s, 100), RangeError);
});

test("rational Eco10 rejects a modular alias and a denominator divisible by the proof prime", async () => {
  const { ecoEquations, ecoProofPrime } = await import("./eco-quotient.ts");
  const variables = Array.from({ length: 10 }, (_, i) => "x" + i);
  const ideal = {
    variables,
    characteristic: 0,
    polynomials: ecoEquations(variables),
    order: "grevlex",
  };
  const candidate = proposeGroebner(ideal);
  assert.equal(verifyGroebner(ideal, candidate).status, "proven");
  for (const added of [String(ecoProofPrime), "1//" + String(ecoProofPrime)]) {
    const basis = candidate.basis.map((v, i) =>
      i === 0 ? v + " + " + added : v,
    );
    assert.equal(
      verifyGroebner(ideal, { ...candidate, basis }).status,
      "unchecked",
    );
  }
});

test("degree certificates bind full-rank blocks to the affine source", () => {
  const s = ideal(["x^2 + y^2 - 1", "x*y - 1"], 101);
  const input = s.polynomials.map((text) => parseIdealPolynomial(s, text));
  const { basis, witness } = guidedBasis(input, 101n, 10000);
  const proposal = {
    basis: basis.map(printPolynomial),
    pairs: [],
    degreeWitness: witness,
  };
  assert.ok(witness.some(Array.isArray));
  assert.equal(verifyGroebner(s, proposal).artifact.dimension, 4);
  const rejects = (change) =>
    assert.equal(
      verifyGroebner(s, { ...proposal, ...change }).status,
      "unchecked",
    );
  rejects({ degreeWitness: [witness[0], witness[0], ...witness.slice(2)] });
  rejects({ degreeWitness: [...witness.slice(0, -1), [0, basis.length - 1]] });
  rejects({
    basis: [...proposal.basis.slice(0, -1), proposal.basis.at(-1) + " + 1"],
  });
  rejects({
    basis: proposal.basis.slice(0, -1),
    degreeWitness: witness.slice(0, -1),
  });
  assert.equal(
    verifyGroebner({ ...s, characteristic: 0 }, proposal).status,
    "unchecked",
  );
  assert.equal(
    verifyGroebner(
      { ...s, polynomials: ["x^2 + y^2 - 2", "x*y - 1"] },
      proposal,
    ).status,
    "unchecked",
  );
});

test("rational graded certificates replay lifted rows over the original field", () => {
  const s = ideal(["3/2*x^2 + 3/2*y^2 - 1", "x*y - 1/5"]);
  const input = s.polynomials.map((text) => parseIdealPolynomial(s, text));
  const { basis, witness } = rationalGuidedBasis(input, 10000, () => {});
  const proposal = {
    basis: basis.map(printPolynomial),
    pairs: [],
    degreeWitness: witness,
  };
  assert.equal(verifyGroebner(s, proposal).artifact.dimension, 4);
  // A change divisible by both the lifting prime and the rank-test prime
  // has zero residue at each one, but changes the exact affine ideal.
  const alias = ((193n << 540n) + 1n) * 1073741827n;
  const forged = [...proposal.basis];
  forged[0] += " + " + alias;
  assert.equal(
    verifyGroebner(s, { ...proposal, basis: forged }).status,
    "unchecked",
  );
  assert.equal(
    verifyGroebner(s, {
      ...proposal,
      degreeWitness: [witness[0], witness[0], ...witness.slice(2)],
    }).status,
    "unchecked",
  );
});

test("Hilbert-guided batches reach the degree product on a ten-variable complete intersection", () => {
  const variables = Array.from({ length: 10 }, (_, i) => "x" + i);
  const source = {
    order: "grevlex",
    characteristic: 101,
    variables,
    polynomials: [
      "x0 - 1",
      "x1^2 + x2^2 - 1",
      "x1*x2 - 1",
      ...variables.slice(3).map((v) => v + "^2 - 1"),
    ],
  };
  const proposed = proposeGroebner(source);
  assert.ok(proposed.degreeWitness.some(Array.isArray));
  assert.equal(verifyGroebner(source, proposed).artifact.dimension, 512);
  const altered = {
    ...source,
    polynomials: source.polynomials.with(2, "x1^2 + x2^2 - 1"),
  };
  assert.equal(verifyGroebner(altered, proposed).status, "unchecked");
  assert.equal(
    verifyGroebner(altered, proposeGroebner(altered)).status,
    "proven",
  );
});

test("packed rational membership rejects changes to standard coefficients", () => {
  const variables = Array.from({ length: 10 }, (_, i) => "x" + i);
  const source = {
    order: "grevlex",
    characteristic: 0,
    variables,
    polynomials: [
      "x0 - 1",
      "3/2*x1^2 + 3/2*x2^2 - 1",
      "x1*x2 - 1/5",
      ...variables.slice(3).map((v) => v + "^2 - 1"),
    ],
  };
  const proposed = proposeGroebner(source);
  const checked = verifyGroebner(source, proposed);
  assert.equal(checked.status, "proven");
  assert.equal(checked.artifact.dimension, 512);
  assert.ok(checked.artifact.residualBoundBits > 0);
  const alias = ((643n << 806n) + 1n) * 1073741827n;
  for (const delta of [String(alias), "x2 - 1", "1//7"]) {
    const basis = [...proposed.basis];
    basis[basis.length - 1] += " + " + delta;
    assert.equal(
      verifyGroebner(source, { ...proposed, basis }).status,
      "unchecked",
    );
  }
  const witness = [...proposed.degreeWitness];
  witness[witness.length - 1] = [0, witness.length - 1];
  assert.equal(
    verifyGroebner(source, { ...proposed, degreeWitness: witness }).status,
    "unchecked",
  );
});
