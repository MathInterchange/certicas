import { test } from "node:test";
import assert from "node:assert/strict";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { firstOrderStudy } from "./first-order-study.ts";

const get = (i) =>
  structuredClone(eRequests.find((r) => r.id === "E" + i).source);
const plus = (x, y) => ["Add", x, y],
  mul = (x, y) => ["Multiply", x, y];
const eq = (x, y) => ["Equal", x, y];
function build(a, P, iv) {
  const t = "t",
    f = ["f", t],
    d = ["D", f, t],
    equation = eq(plus(d, mul(a, f)), mul(P, ["Power", f, 3]));
  const initial = iv ? [eq(["f", iv[0]], iv[1])] : [];
  return {
    command: ["DSolve", ["List", equation, ...initial], "f", t],
    equation,
    initial,
  };
}
function change(v, index, q) {
  const result = structuredClone(v),
    b = result[index],
    rad = b[1][2][1];
  rad[1] = q;
  b[2][2][1] = structuredClone(rad);
  return result;
}
test("E68 covers the equilibrium and both signs on positive-radicand intervals", () => {
  const p = firstOrderStudy(get(68)),
    a = p.assess(p.value);
  assert.equal(a.status, "proven");
  assert.deepEqual(a.artifact.obligations, {
    regularity: "proven",
    residual: "proven",
    generality: "proven",
    initial: "not specified",
    uniqueness: "not claimed",
  });
  assert.deepEqual(p.value[1][1][2][1][1], plus("x", ["Divide", 1, 2]));
  assert.equal(p.post(p.value).length, 3);
  for (const v of [0, p.value[1], ["Set", p.value[1], p.value[2]]]) {
    const b = p.assess(v);
    assert.equal(b.status, "unchecked");
    assert.equal(b.artifact.obligations.residual, "proven");
    assert.equal(b.artifact.obligations.generality, "unchecked");
  }
  const wrong = change(p.value, 1, "x"),
    b = p.assess(wrong);
  assert.equal(b.status, "refuted");
  assert.equal(b.artifact.obligations.residual, "refuted");
  assert.equal(b.point.x.numerator, "0");
  assert.equal(b.point.C1.numerator, "1");
  assert.notDeepEqual(p.post(wrong), p.post(p.value));
  const alternate = change(p.value, 1, ["Divide", plus(mul(2, "x"), 1), 2]);
  assert.equal(p.assess(alternate).status, "proven");
  const unsafe = structuredClone(p.value);
  unsafe[1][2] = ["GreaterEqual", unsafe[1][1][2][1], 0];
  assert.equal(p.assess(unsafe).status, "unchecked");
  assert.equal(p.post(unsafe), undefined);
});
test("polynomial forcing, rational linear coefficients and zero rate", () => {
  for (const a of [0, -2, ["Divide", 3, 2]]) {
    const s = build(a, plus(["Power", "t", 3], 1));
    const p = firstOrderStudy(s);
    assert.equal(p.assess(p.value).status, "proven");
  }
});
test("initial value fixes the sign and constant or selects the zero solution", () => {
  for (const y0 of [-2, ["Divide", 3, 4], 0]) {
    const s = build(2, plus("t", 4), [["Divide", 1, 2], y0]);
    const p = firstOrderStudy(s),
      check = p.assess(p.value);
    assert.equal(check.status, "proven");
    assert.equal(check.artifact.obligations.initial, "proven");
    assert.equal(check.artifact.obligations.uniqueness, "proven");
    if (!y0) {
      assert.equal(p.value, 0);
      continue;
    }
    const bad = structuredClone(p.value);
    bad[1][1] *= -1;
    const a = p.assess(bad);
    assert.equal(a.status, "refuted");
    assert.equal(a.artifact.obligations.residual, "proven");
    assert.equal(a.artifact.obligations.initial, "refuted");
    assert.deepEqual(a.point.t, { numerator: "1", denominator: "2" });
  }
});
test("unsupported problems, inconsistent source metadata and other constraints", () => {
  for (const i of [63, 65, 66, 67, 69, 70, 71, 72, 73])
    assert.equal(firstOrderStudy(get(i)), undefined);
  for (const change of [
    { equation: eq(0, 0) },
    { domains: { x: "complex" } },
    { initial: [eq(["y", 0], 1)] },
    { premises: [["Greater", "x", 0]] },
  ]) {
    assert.equal(firstOrderStudy({ ...get(68), ...change }), undefined);
  }
  const singular = build(1, ["Divide", "t", "t"]);
  assert.equal(firstOrderStudy(singular), undefined);
});
