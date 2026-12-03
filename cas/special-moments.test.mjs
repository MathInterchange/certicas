import assert from "node:assert/strict";
import test from "node:test";
import { specialMoment } from "./special-moments.ts";
const I = (f, hi = "PositiveInfinity") => [
  "Integrate",
  f,
  ["Tuple", "t", 0, hi],
];
const mul = (a, b) => ["Multiply", a, b],
  exp = (k) => ["Exp", mul(k, "t")],
  wave = (k) => ["BesselJ", 0, mul(k, "t")];
test("ordinary Bessel convergence is separate from its Abel limit", () => {
  const ordinary = specialMoment(I(wave(-3)));
  assert.deepEqual(ordinary.value, ["Divide", 1, 3]);
  assert.equal(
    ordinary.assess(ordinary.value).artifact.convergence,
    "conditional",
  );
  const damped = specialMoment(I(mul(wave(4), exp(-3))));
  assert.deepEqual(damped.value, ["Divide", 1, 5]);
  assert.equal(damped.assess(damped.value).artifact.convergence, "absolute");
  assert.equal(specialMoment(I(mul(wave(1), exp(1)))), undefined);
  assert.equal(specialMoment(I(wave(0))), undefined);
});
test("logarithmic and erfc moments bind scales and both endpoints", () => {
  const u = ["Divide", "t", 2];
  const beta = specialMoment(I(mul(["Ln", u], ["Ln", ["Subtract", 1, u]]), 2));
  const gamma = specialMoment(
    I(mul(["Power", ["Ln", mul(6, "t")], 2], exp(-2))),
  );
  const erfc = specialMoment(I(["Power", ["Erfc", mul(3, "t")], 2]));
  for (const q of [beta, gamma, erfc]) {
    assert.equal(q.assess(q.value).status, "proven");
    assert.equal(q.assess(1).status, "unchecked");
  }
  assert.equal(
    specialMoment(I(mul(["Ln", u], ["Ln", ["Subtract", 1, u]]), 3)),
    undefined,
  );
  assert.equal(
    specialMoment(I(["Power", ["Erfc", mul(-1, "t")], 2])),
    undefined,
  );
});
