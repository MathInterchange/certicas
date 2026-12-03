import { test } from "node:test";
import assert from "node:assert/strict";
import { circularBeta } from "./circular-beta.ts";
import { integrate } from "./integrate.ts";
const S = ["Sin", "x"],
  C = ["Cos", "x"],
  p = (w, n, d) => ["Power", w, ["Divide", n, d]];
test("beta indices and the elementary criterion bind the actual input, including a terminating binomial", async () => {
  for (const [f, indices, elementary] of [
    [
      ["Sqrt", C],
      [
        ["Divide", 1, 2],
        ["Divide", 3, 4],
      ],
      false,
    ],
    [["Multiply", ["Sqrt", S], ["Power", C, 3]], [["Divide", 3, 4], 2], true],
    [
      ["Multiply", p(S, 1, 3), p(C, -1, 3)],
      [
        ["Divide", 2, 3],
        ["Divide", 1, 3],
      ],
      true,
    ],
    [
      [
        "Divide",
        ["Multiply", p(S, 1, 3), p(C, 1, 3)],
        ["Multiply", p(S, 4, 3), p(C, 4, 3)],
      ],
      [0, 0],
      true,
    ],
  ]) {
    const plan = circularBeta(f, []),
      v = plan.value(),
      proof = plan.assess(v);
    assert.deepEqual(proof.artifact.indices, indices);
    assert.equal(proof.artifact.chebyshev.elementary, elementary);
    assert.equal(plan.assess(["Negate", v]).status, "unchecked");
    assert.equal((await integrate(f)).trace.summary.status, "valid");
  }
  assert.equal(
    circularBeta(["Multiply", ["Sqrt", S], ["Cos", ["Power", "x", 2]]], []),
    undefined,
  );
});
test("linearity binds each signed moment of a polynomial amplitude", async () => {
  const { circularBetaSum } = await import("./circular-beta-sum.ts");
  const f = [
    "Divide",
    ["Power", ["Add", "a", C], 3],
    ["Power", S, ["Divide", 3, 2]],
  ];
  const plan = circularBetaSum(f, ["a"]),
    F = plan.value();
  assert.equal(plan.assess(F).artifact.moments.length, 4);
  assert.equal(plan.assess(["Add", F[1], 0]).status, "unchecked");
  assert.equal(plan.premises.length, 1);
  assert.equal(
    (await integrate(f, { parameters: ["a"] })).trace.summary.status,
    "valid",
  );
});
test("half-angle square keeps the sign of the original scale and the original phase", async () => {
  const { shiftedCircularBeta } = await import("./shifted-circular-beta.ts");
  for (const w of [S, C]) {
    const f = ["Power", ["Add", "a", ["Multiply", "a", w]], ["Divide", 5, 2]];
    const study = shiftedCircularBeta(f, ["a"]),
      F = study.value();
    assert.equal(study.assess(F).status, "proven");
    assert.equal(study.assess(["Negate", F]).status, "unchecked");
    assert.equal(
      (await integrate(f, { parameters: ["a"] })).trace.summary.status,
      "valid",
    );
  }
  assert.equal(shiftedCircularBeta(["Sqrt", ["Add", 2, C]], []), undefined);
});
test("a logarithmic change of variable preserves its zero order and the sign of x", async () => {
  const { waveSubstitution } = await import("./wave-substitution.ts");
  const L = ["Ln", ["Multiply", "c", ["Power", "x", "n"]]],
    f = ["Divide", p(["Cosh", L], 5, 2), "x"];
  const plan = waveSubstitution(f, ["c", "n"]),
    F = plan.value();
  assert.equal(plan.assess(F).status, "proven");
  assert.deepEqual(F[1], ["Equal", "n", 0]);
  assert.deepEqual(F[2][2], ["Divide", ["Ln", ["Power", "x", 2]], 2]);
  assert.equal(plan.assess(F[4]).status, "unchecked");
  assert.equal(
    (await integrate(f, { parameters: ["c", "n"] })).trace.summary.status,
    "valid",
  );
});
test("an interior beta anchor covers negative symbolic orders without a parameter pole", async () => {
  const { parametricCircularBeta } =
    await import("./parametric-circular-beta.ts");
  const f = ["Divide", ["Power", S, "m"], ["Power", C, 2]],
    plan = parametricCircularBeta(f, ["m"]),
    F = plan.value();
  assert.equal(plan.assess(F).status, "proven");
  assert.deepEqual(plan.assess(F).artifact.interiorAnchor, ["Divide", 1, 2]);
  assert.equal(plan.assess(["Negate", F]).status, "unchecked");
  assert.equal(
    (await integrate(f, { parameters: ["m"] })).trace.summary.status,
    "valid",
  );
  assert.equal(parametricCircularBeta(["Power", C, "m"], ["m"]), undefined);
});
test("rational slope powers have elementary real partial fractions", () => {
  const plan = circularBeta(["Power", ["Tan", "x"], ["Divide", 1, 2]], []),
    F = plan.value();
  assert.deepEqual(plan.assess(F).artifact.partialFractions, {
    numeratorDegree: 2,
    properNumeratorDegree: 2,
    denominatorDegree: 4,
  });
  assert.match(JSON.stringify(F), /Arctan/);
  assert.doesNotMatch(JSON.stringify(F), /Hypergeometric/);
});
