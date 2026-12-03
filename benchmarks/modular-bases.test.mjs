import test from "node:test";
import assert from "node:assert/strict";
import { modularBasisTrial } from "./modular-bases.mjs";
import {
  proposeBatchedBasis,
  proposeGroebner,
  verifyGroebner,
} from "../cas/groebner.ts";
const source = {
  variables: ["x", "y", "z"],
  order: "grevlex",
  characteristic: 0,
  polynomials: ["x^2 - 3//7*y", "y^2 - z", "x*y*z - 1"],
};
test("shared sparse pivot rows give independently replayable ideal-membership witnesses", () => {
  const field = { ...source, characteristic: 101 };
  const batch = proposeBatchedBasis(field);
  assert.deepEqual(new Set(batch.basis), new Set(proposeGroebner(field).basis));
  assert.equal(verifyGroebner(field, batch).status, "proven");
  assert.equal(
    verifyGroebner(field, { ...batch, basis: ["1"] }).status,
    "unchecked",
  );
});
test("rational reconstruction survives a bad first denominator and a degree drop modulo the first prime", () => {
  for (const bad of ["1//1073741827*x^2 - y", "1073741827*x^2 - y"]) {
    const ideal = { ...source, polynomials: [bad, "y^2 - z", "z - 1"] };
    const trial = modularBasisTrial(ideal, { batched: true });
    assert.equal(trial.check.status, "proven");
    assert.deepEqual(
      new Set(trial.proposal.basis),
      new Set(proposeGroebner(ideal).basis),
    );
  }
});
test("graded dimension closes the reverse inclusion only for equal finite dimensions", () => {
  const ideal = { ...source, polynomials: ["x^2-y", "y^2-z", "z^2-1"] };
  const raw = { ...proposeGroebner(ideal), pairs: [], dimensionPrime: 101 };
  const check = verifyGroebner(ideal, raw);
  assert.equal(check.status, "proven");
  assert.equal(check.artifact.dimensionWitness.dimension, 8);
  for (const bad of [
    { ...raw, basis: ["1"] },
    { ...raw, dimensionPrime: 4 },
    { ...raw, basis: ["x", "y", "z"] },
  ])
    assert.equal(verifyGroebner(ideal, bad).status, "unchecked");
  const escaping = { ...ideal, polynomials: ["101*x^2 - x", "y", "z"] };
  assert.equal(
    verifyGroebner(escaping, {
      basis: ["x", "y", "z"],
      pairs: [],
      dimensionPrime: 101,
    }).status,
    "unchecked",
  );
});
