import test from "node:test";
import assert from "node:assert/strict";
import { airyStudy } from "./airy-study.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";
const E = (i) =>
  structuredClone(eRequests.find((r) => r.id === "E" + i).source);
const ai = (z) => ["AiryAi", z],
  bi = (z) => ["AiryBi", z],
  mul = (a, b) => ["Multiply", a, b],
  add = (a, b) => ["Add", a, b];
const q = (a, b) => ["Divide", a, b],
  eq = (a, b) => ["Equal", a, b];
function make(f) {
  const u = ["f", "t"],
    lhs = ["D", ["D", u, "t"], "t"],
    equation = eq(lhs, mul(u, f));
  return {
    command: ["DSolve", ["List", equation], "f", "t"],
    equation,
    initial: [],
  };
}
test("E63 complete Airy family, residual and Wronskian have separate checks", () => {
  const p = airyStudy(E(63)),
    v = p.assess(p.value);
  assert.deepEqual(p.value, add(mul("C1", ai("x")), mul("C2", bi("x"))));
  assert.equal(v.status, "proven");
  assert.deepEqual(v.artifact.airyBasisWronskian, q(1, "Pi"));
  assert.deepEqual(p.post(p.value), [0]);
  assert.equal(v.artifact.domain, "real line");
  for (const incomplete of [
    0,
    ai("x"),
    add(mul("C1", ai("x")), mul("C1", bi("x"))),
  ]) {
    const a = p.assess(incomplete);
    assert.equal(a.status, "unchecked");
    assert.equal(a.artifact.obligations.residual, "proven");
    assert.equal(a.artifact.obligations.generality, "unchecked");
    assert.deepEqual(p.post(incomplete), [0]);
  }
  const mixed = add(
    mul(add(add("C1", "C2"), 1), ai("x")),
    mul(["Subtract", "C1", "C2"], bi("x")),
  );
  assert.equal(p.assess(mixed).artifact.coefficientDeterminant, "-2");
  assert.equal(p.assess(mixed).status, "proven");
  // Different syntax and grouping still reconstruct the same derivative.
  assert.equal(
    p.assess(add(mul("C2", add(ai("x"), bi("x"))), mul("C1", ai(mul(1, "x")))))
      .status,
    "proven",
  );
  const wrong = add(mul("C1", ai(add("x", 1))), mul("C2", bi("x")));
  assert.equal(p.assess(wrong).artifact.obligations.residual, "unchecked");
  assert.deepEqual(p.post(wrong), [ai(add("x", 1))]);
});
test("positive, negative and rational changes of variable have the right offset and orientation", () => {
  for (const [a, b, c, shift] of [
    [8, 7, 2, q(7, 4)],
    [-8, 7, -2, q(7, 4)],
    [q(1, 8), 2, q(1, 2), 8],
  ]) {
    const p = airyStudy(make(add(mul(a, "t"), b))),
      phase = add(mul(c, "t"), shift);
    const answer = add(mul("C1", ai(phase)), mul("C2", bi(phase)));
    assert.equal(p.assess(answer).status, "proven");
    assert.deepEqual(p.assess(answer).artifact.airyBasisWronskian, q(c, "Pi"));
    assert.deepEqual(p.post(answer), [0]);
  }
});
test("IVPs, singular or non-affine coefficients and other contexts are declined", () => {
  for (const i of [64, 65, 67, 68, 69, 70, 71, 72, 73])
    assert.equal(airyStudy(E(i)), undefined);
  for (const f of [2, mul(2, "t"), q("t", "t"), ["Power", "t", 2]])
    assert.equal(airyStudy(make(f)), undefined);
  const s = make("t");
  s.command[1].push(eq(["f", 0], 2));
  assert.equal(airyStudy(s), undefined);
  for (const patch of [
    { domains: { x: "complex" } },
    { initial: [eq(["y", 0], 3)] },
    { premises: [["Greater", "x", 0]] },
    { equation: eq(0, 0) },
  ])
    assert.equal(airyStudy({ ...E(63), ...patch }), undefined);
  assert.equal(
    airyStudy(E(63)).assess(["Divide", ai("x"), "x"]).status,
    "unchecked",
  );
});
