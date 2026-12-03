import test from "node:test";
import assert from "node:assert/strict";
import { checkLinearIVP, solveLinearIVP } from "./linear-ivp.ts";
const p = {
  variable: "t",
  dependent: "y",
  coefficient: [-2],
  initialAt: 0,
  initialValue: 1,
};
test("IVP checks the residual, datum and uniqueness separately", async () => {
  const solution = await solveLinearIVP(p);
  assert.equal(solution.trace.summary.status, "valid");
  const receipt = solution.trace.context.received[0];
  const wrong = await checkLinearIVP(
    p,
    ["Multiply", 2, ["Exp", ["Multiply", -2, "t"]]],
    receipt,
  );
  const obligations = wrong.trace.steps[0].description.params.obligations;
  assert.equal(obligations.residual.status, "proven");
  assert.equal(obligations.initial_value.status, "refuted");
  assert.equal(obligations.uniqueness.status, "proven");
  assert.deepEqual(wrong.trace.steps[0].assessment.evidence.point, {
    t: { numerator: "0", denominator: "1" },
  });
  const wrongSlope = await checkLinearIVP(p, 1, receipt);
  assert.equal(
    wrongSlope.trace.steps[0].description.params.obligations.residual.status,
    "refuted",
  );
  const hole = await checkLinearIVP(p, ["Divide", "t", "t"], receipt);
  assert.equal(hole.trace.summary.status, "incomplete");
});
test("the coefficient, initial point and value may vary independently", async () => {
  const a = await solveLinearIVP({
    ...p,
    coefficient: [1, 2],
    initialAt: 2,
    initialValue: "-3/2",
  });
  assert.equal(a.trace.summary.status, "valid");
  assert.equal(
    (await solveLinearIVP({ ...p, coefficient: [0], initialValue: 0 })).value,
    0,
  );
});

test("matrix IVP checks each component, including repeated eigenvalues", async () => {
  const { solveLinearSystem, checkLinearSystem } = await import(
    "./linear-system.ts"
  );
  const p = {
    variable: "t",
    components: ["u", "v"],
    matrix: [
      [3, 2],
      [0, 3],
    ],
    initial: [2, -1],
  };
  const result = await solveLinearSystem(p);
  assert.equal(result.trace.summary.status, "valid");
  const bad = structuredClone(result.value);
  bad[1] = ["Negate", bad[1]];
  const checked = await checkLinearSystem(
    p,
    bad,
    result.trace.context.received[0],
  );
  assert.equal(checked.trace.summary.status, "refuted");
  const obligations = checked.trace.steps[0].description.params.obligations;
  assert.equal(obligations["initial_value.v"], "refuted");
  assert.equal(obligations["residual.u"], "refuted");
  const nilpotent = await solveLinearSystem({
    ...p,
    matrix: [
      [0, 1],
      [0, 0],
    ],
  });
  assert.equal(nilpotent.trace.summary.status, "valid");
  await assert.rejects(
    solveLinearSystem({
      ...p,
      matrix: [
        [0, 1],
        [-1, 0],
      ],
    }),
  );
});
