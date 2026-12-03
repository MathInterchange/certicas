import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { checkCoverage } from "../benchmarks/coverage-probe.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const source = (i) => eRequests.find((j) => j.index === i).source;
const div = (a, b) => ["Divide", a, b],
  mul = (a, b) => ["Multiply", a, b],
  sq = (a) => ["Power", a, 2];
const causal = (u, f) => ["Which", ["Less", "t", u], 0, "True", f];
const command = (f) => ({ command: ["InverseLaplaceTransform", f, "s", "t"] });
test("the inverse of a repeated quadratic pole is checked by transforming each submitted mode", () => {
  const s = checkedRequest(source(89));
  assert.equal(s.relation, "has_unilateral_laplace_transform");
  const sin = ["Sin", "t"],
    cos = ["Cos", "t"];
  assert.equal(
    s.assess(causal(0, div(["Subtract", sin, mul(cos, "t")], 2))).status,
    "proven",
  );
  assert.deepEqual(
    s.assess(causal(0, div(["Add", sin, mul(cos, "t")], 2))).open,
    ["forward_transform_identity"],
  );
  assert.equal(s.assess(s.value[4]).status, "unchecked");
  const q = ["Add", sq(["Subtract", "s", 2]), 9];
  for (const [den, reason] of [
    [q, "sine and cosine moments"],
    [sq(q), "sine and cosine moments"],
    [["Sqrt", q], "Bessel J0"],
  ]) {
    const c = checkedRequest(command(div(-5, den)));
    assert.equal(c.assess(c.value).artifact.mode, reason);
    assert.deepEqual(c.assess(c.value).artifact.absoluteConvergence, [
      "Greater",
      ["Real", "s"],
      2,
    ]);
    const noShift = structuredClone(c.value);
    noShift[4] = noShift[4][2];
    assert.equal(c.assess(noShift).status, "unchecked");
  }
});
test("a delayed causal step binds its delay, and either convention at the jump has the same transform", async () => {
  const src = source(90),
    s = checkedRequest(src);
  assert.equal(s.assess(causal(2, 1)).status, "unchecked");
  const left = structuredClone(s.value);
  left[1][0] = "LessEqual";
  assert.equal(s.assess(left).artifact.jumpValueFixedByTransform, false);
  const receipt = await checkCoverage(src, left, {
    id: "student",
    engine: "student",
    representation: "MathJSON",
  });
  assert.match(
    receipt.trace.steps[0].proposal.request.input.latex,
    /mathcal.*s.*t/,
  );
  assert.equal(receipt.trace.steps[0].assessment.status, "proven");
  assert.equal(
    checkedRequest({
      ...src,
      recipe: { ...src.recipe, convention: "bilateral" },
    }),
    undefined,
  );
  assert.equal(checkedRequest(command(div(["Exp", "s"], "s"))), undefined);
});
test("the principal square root selects the order-zero Bessel kernel", () => {
  const c = checkedRequest(source(95));
  assert.equal(c.assess(c.value).status, "proven");
  assert.equal(c.assess(causal(0, ["BesselJ", 1, "t"])).status, "unchecked");
  assert.equal(
    checkedRequest({ ...source(95), relation: "equal_up_to_constant" }),
    undefined,
  );
});
