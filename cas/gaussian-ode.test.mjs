import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkCoverage } from "../benchmarks/coverage-probe.mjs";
const [hom, ivp] = [69, 70].map(
  (i) => eRequests.find((r) => r.index === i).source,
);
test("the Gaussian homogeneous residual and completeness of the initial map are independent", () => {
  const s = checkedRequest(hom),
    [, g, [, , weightedMoment]] = s.value;
  assert.deepEqual(s.post(s.value), [0]);
  assert.equal(s.assess(s.value).artifact.initialMapDeterminant, "1");
  assert.deepEqual(s.assess(g).open, ["complete_solution_family"]);
  const remapped = [
    "Multiply",
    g,
    ["Add", ["Multiply", 2, "C2"], ["Multiply", "C1", weightedMoment[2]]],
  ];
  assert.equal(s.assess(remapped).artifact.initialMapDeterminant, "-2");
  assert.equal(s.assess(remapped).status, "proven");
  const wrong = ["Multiply", "x", s.value];
  assert.ok(s.assess(wrong).open.includes("differential_residual"));
  assert.notDeepEqual(s.post(wrong), [0]);
});
test("both rational IVP data are checked against the submitted solution", async () => {
  const s = checkedRequest(ivp),
    g = checkedRequest(hom).value[1],
    secondBasis = ["Multiply", g, checkedRequest(hom).value[2][2][2]];
  assert.equal(s.assess(s.value).status, "proven");
  assert.deepEqual(s.post(s.value), [0, 0, 0]);
  for (const [extra, post] of [
    [g, [0, 1, 0]],
    [secondBasis, [0, 0, 1]],
  ]) {
    const wrong = ["Add", s.value, extra];
    assert.deepEqual(s.post(wrong), post);
    const result = await checkCoverage(ivp, wrong, {
      id: "student",
      engine: "student",
      representation: "MathJSON",
    });
    assert.equal(result.trace.steps[0].assessment.status, "refuted");
    assert.deepEqual(result.trace.steps[0].assessment.evidence.point, {
      x: { numerator: "0", denominator: "1" },
    });
  }
  assert.ok(
    s
      .assess(["Add", s.value, ["Multiply", "C1", g]])
      .open.includes("initial_value"),
  );
});
test("rational k, nonzero initial values and cubic Gaussian forcing", () => {
  const x = "t",
    y = "u",
    k = ["Divide", 3, 2],
    sq = ["Power", x, 2],
    grow = ["Exp", ["Divide", ["Multiply", k, sq], 2]],
    decay = ["Exp", ["Negate", grow[1]]];
  const potential = [
    "Multiply",
    [y, x],
    ["Add", k, ["Multiply", ["Divide", 9, 4], sq]],
  ];
  const deriv = ["D", ["D", [y, x], x], x];
  const eq = [
    "Equal",
    ["Subtract", deriv, potential],
    ["Multiply", decay, ["Power", x, 3]],
  ];
  const init = [
    ["Equal", ["Apply", ["Derivative", y, 1], 0], -3],
    ["Equal", [y, 0], ["Rational", 1, 5]],
  ];
  const source = {
    command: ["DSolve", ["List", eq, ...init], y, x],
    equation: eq,
    initial: init,
  };
  const study = checkedRequest(source);
  assert.equal(study.assess(study.value).status, "proven");
  assert.deepEqual(study.post(study.value), [0, 0, 0]);
  for (const changes of [
    { domains: { t: "complex" } },
    { initial: [] },
    { premises: [["Greater", x, 1]] },
  ])
    assert.equal(checkedRequest({ ...source, ...changes }), undefined);
  const changed = structuredClone(source.command);
  changed[1][1][2][1] = grow;
  assert.equal(checkedRequest({ command: changed }), undefined);
});
