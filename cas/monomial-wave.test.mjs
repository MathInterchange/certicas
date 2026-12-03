import test from "node:test";
import assert from "node:assert/strict";
import { monomialWave } from "./monomial-wave.ts";
import { integrate } from "./integrate.ts";
import { printCandidate } from "../benchmarks/reference.mjs";
const wave = (h, m = "m", n = "n") => [
  "Multiply",
  ["Power", ["Multiply", "g", "x"], m],
  [h, ["Add", "a", ["Multiply", "b", ["Power", "x", n]]]],
];
test("even and odd Taylor moments bind the original phase, resonance and value at the origin", async () => {
  for (const h of ["Sin", "Cos", "Sinh", "Cosh"]) {
    const f = wave(h),
      pars = ["a", "b", "g", "m", "n"],
      q = monomialWave(f, pars),
      v = q.value();
    assert.equal(q.assess(v).status, "proven");
    assert.ok(printCandidate(v, pars).includes("PositiveInfinity"));
    for (const mutate of [
      (u) => (u[2] = 1),
      (u) => (u[4][1][2] = 1),
      (u) => (u[4][2][1][2][2][3] = 10),
      (u) => (u[4][2][1][2][1][2][2] = 1),
      (u) => (u[4][2][2][2][1][1][2][1] = 1),
    ]) {
      const bad = structuredClone(v);
      mutate(bad);
      assert.equal(q.assess(bad).status, "unchecked");
    }
    const result = await integrate(f, { parameters: pars });
    assert.equal(result.trace.summary.status, "valid");
    assert.deepEqual(result.trace.steps[0].assessment.used, []);
  }
});
test("constant phases, zero scales and symbolic negative-base powers preserve the source monomial", () => {
  for (const f of [
    wave("Cos", -1, 0),
    wave("Sinh", 2, -3),
    [
      "Multiply",
      ["Power", ["Multiply", 0, "x"], "m"],
      ["Sin", ["Power", "x", "n"]],
    ],
  ]) {
    const p = monomialWave(f, ["a", "b", "g", "m", "n"]);
    assert.equal(p.assess(p.value()).status, "proven");
  }
  assert.equal(monomialWave(["Sin", ["Power", "x", "x"]], []), undefined);
});

test("square reduction binds both coefficients of the double-angle identity", () => {
  for (const name of ["Sin", "Cos", "Sinh", "Cosh"]) {
    const base = wave(name),
      f = ["Multiply", base[1], ["Power", base[2], 2]];
    const q = monomialWave(f, ["a", "b", "g", "m", "n"]),
      v = q.value();
    assert.equal(q.assess(v).status, "proven");
    const wrong = structuredClone(v);
    wrong[4][2][1][1] = 0;
    assert.equal(q.assess(wrong).status, "unchecked");
  }
  for (const s of ["x", "True", "PositiveInfinity"])
    assert.equal(monomialWave(["Sin", ["Power", "x", s]], [s]), undefined);
});
