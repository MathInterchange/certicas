import test from "node:test";
import assert from "node:assert/strict";
import { logisticMoment } from "./logistic-moment.ts";
import { monomialWavePullback } from "./monomial-wave-pullback.ts";
test("exponential binomials and wave pullbacks bind the coordinate differential", () => {
  const E = [
    "Power",
    ["Power", "F", ["Add", "a", ["Multiply", "b", "x"]]],
    "n",
  ];
  const f = [
    "Multiply",
    ["Power", ["Add", 3, "x"], "m"],
    ["Power", ["Add", 2, ["Multiply", 3, E]], -1],
  ];
  const p = logisticMoment(f, ["a", "b", "F", "n", "m"]);
  assert.equal(p.assess(p.value()).status, "proven");
  assert.ok(JSON.stringify(p.value()).includes("BinomialKummerMoment"));
  const g = [
    "Multiply",
    ["Power", "x", "m"],
    ["Power", ["Sinh", ["Add", 2, ["Power", "x", "n"]]], 3],
  ];
  const study = monomialWavePullback(g, ["n", "m"]);
  assert.deepEqual(study.value()[2], ["Power", "x", "n"]);
  assert.equal(study.assess(study.value()).status, "proven");
  const changed = structuredClone(study.value());
  changed[1][1][4] = 0;
  assert.equal(study.assess(changed).status, "unchecked");
});
