import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { checkCoverage } from "../benchmarks/coverage-probe.mjs";

const request = () => ({
  command: null,
  recipe: {
    kind: "linear_dae_ivp",
    variable: "t",
    components: ["x", "z"],
    mass: [
      [2, 0],
      [0, 0],
    ],
    matrix: [
      [3, -2],
      [4, 0],
    ],
    forcing: [1, ["Multiply", -4, ["Square", "t"]]],
    initialTime: 1,
    initial: [1, 0],
  },
});
test("index-two descriptor IVP checks the original rows and both initial values", async () => {
  const src = request(),
    s = checkedRequest(src),
    a = s.assess(s.value);
  assert.equal(a.status, "proven");
  assert.deepEqual(a.artifact.inverseATimesE, [
    ["0", "0"],
    ["-1", "0"],
  ]);
  assert.deepEqual(a.artifact.initialChecks, [true, true]);
  assert.equal(s.assess("EmptySet").status, "refuted");
  const r = await checkCoverage(src, s.value, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    representation: "MathJSON",
    command: JSON.stringify(src.recipe),
  });
  assert.equal(r.trace.summary.status, "valid");
  assert.equal(
    r.trace.steps[0].proposal.request.relation.kind,
    "complete_classical_solution_family",
  );
  const fake = structuredClone(s.value);
  // Adding a constant survives differentiation. It violates the original constraint.
  fake[1][1] = ["Add", s.value[1][1], 1];
  fake[1][2] = ["Add", s.value[1][2], ["Rational", 3, 2]];
  assert.equal(s.assess(fake).status, "refuted");
  assert.equal(s.assess(fake).artifact.row, 2);
});
test("an inconsistent hidden datum precludes every classical solution", () => {
  const src = request(),
    v = checkedRequest(src).value;
  src.recipe.initial = [1, 1];
  const s = checkedRequest(src);
  assert.equal(s.value, "EmptySet");
  assert.equal(s.assess(v).status, "refuted");
  assert.deepEqual(s.assess(s.value).artifact.initialChecks, [true, false]);
  src.recipe.initial = [4, 0];
  assert.deepEqual(
    checkedRequest(src).assess("EmptySet").artifact.initialChecks,
    [false, true],
  );
  src.recipe.matrix[0][1] = 0;
  assert.equal(checkedRequest(src), undefined);
});
test("an index-three descriptor chain checks hidden constraints and all initial components", () => {
  const s = {
    command: null,
    recipe: {
      kind: "linear_dae_ivp",
      variable: "t",
      components: ["u", "v", "w"],
      mass: [
        [0, 2, 1],
        [0, 0, 3],
        [0, 0, 0],
      ],
      matrix: [
        [2, 1, 0],
        [0, 3, 1],
        [0, 0, 1],
      ],
      forcing: [0, 0, ["Negate", ["Power", "t", 3]]],
      initialTime: 1,
      initial: [["Rational", 31, 6], ["Rational", 8, 3], 1],
    },
  };
  // Compute independent data from the actual descriptor rows: w=t³,
  // v=w'−w/3, and u=v'+w'/2−v/2.
  const q = checkedRequest(s);
  assert.notEqual(q.value, "EmptySet");
  const a = q.assess(q.value);
  assert.equal(a.status, "proven");
  assert.equal(a.artifact.differentiationIndex, 3);
  assert.deepEqual(a.artifact.residuals, [0, 0, 0]);
  const wrong = structuredClone(q.value);
  wrong[1][1] = ["Add", 1, wrong[1][1]];
  assert.equal(q.assess(wrong).artifact.row, 1);
  s.recipe.initial[0] = 0;
  const bad = checkedRequest(s);
  assert.equal(bad.value, "EmptySet");
  assert.equal(bad.assess(q.value).status, "refuted");
});
