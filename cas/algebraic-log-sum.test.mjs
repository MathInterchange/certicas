import test from "node:test";
import assert from "node:assert/strict";
import { algebraicLogSum } from "./algebraic-log-sum.ts";
import { integrate } from "./integrate.ts";
const p = ["Add", ["Subtract", ["Power", "x", 5], "x"], 1];
test("algebraic logarithms certify residues independently of the chosen representative", async () => {
  for (const n of [1, ["Add", 2, "x"]]) {
    const study = algebraicLogSum(["Divide", n, p]);
    const v = study.value();
    assert.equal(study.assess(["Add", 7, v]).status, "proven");
    const equivalent = structuredClone(v);
    equivalent[2] = [
      "List",
      ...v[2].slice(1).map((q, i) => ["Add", q, v[1][i + 1]]),
      1,
    ];
    assert.equal(study.assess(equivalent).status, "proven");
    const bad = structuredClone(v);
    bad[2][1] = ["Add", bad[2][1], 1];
    assert.equal(study.assess(bad).status, "unchecked");
    const altered = structuredClone(v);
    altered[1][1] = 2;
    assert.equal(study.assess(altered).status, "unchecked");
  }
  assert.equal(
    algebraicLogSum(["Divide", 1, ["Power", ["Add", "x", 1], 3]]),
    undefined,
  );
  assert.equal(
    (await integrate(["Divide", 1, p])).trace.summary.status,
    "valid",
  );
});
test("Sturm excludes real poles before emitting an analytic conjugate sum", () => {
  const s = algebraicLogSum(["Divide", 1, ["Add", ["Power", "x", 4], 1]]);
  assert.equal(s.value()[0], "ComplexLogSum");
  assert.equal(s.assess(s.value()).artifact.sturmRealRoots, 0);
  const withPole = algebraicLogSum([
    "Divide",
    1,
    ["Subtract", ["Power", "x", 4], 1],
  ]);
  const invalid = withPole.value().slice();
  invalid[0] = "ComplexLogSum";
  assert.equal(withPole.assess(invalid).status, "unchecked");
});
