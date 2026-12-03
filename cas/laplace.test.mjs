import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const mul = (a, b) => ["Multiply", a, b],
  div = (a, b) => ["Divide", a, b],
  power = (a, n) => ["Power", a, n];
const laplace = (f) => ({ command: ["LaplaceTransform", f, "t", "s"] });
const damp = ["Exp", mul(-2, "t")];
const roc = ["Greater", ["Real", "s"], -2];
test("a unilateral moment records the complex half-plane and rejects removable holes inside it", () => {
  const source = laplace(mul("t", damp));
  const natural = checkedRequest(source);
  const raw = div(1, power(["Add", "s", 2], 2));
  assert.deepEqual(natural.domains, { t: "real", s: "complex" });
  assert.equal(
    natural.assess(["ConditionalExpression", raw, roc]).status,
    "proven",
  );
  assert.deepEqual(natural.assess(raw).open, ["laplace_half_plane"]);
  const restricted = checkedRequest({
    ...source,
    premises: [["GreaterEqual", ["Real", "s"], 0]],
  });
  assert.deepEqual(restricted.assess(raw).used, ["premise-1"]);
  assert.deepEqual(restricted.assess(natural.value).used, []);
  const hole = div("s", mul("s", raw[2]));
  assert.deepEqual(restricted.assess(hole).open, ["frequency_domain_poles"]);
  const boundary = checkedRequest({
    ...source,
    premises: [["GreaterEqual", ["Real", "s"], -2]],
  });
  assert.equal(boundary.value[0], "ConditionalExpression");
  assert.equal(
    checkedRequest({ ...source, convention: "bilateral" }),
    undefined,
  );
});
test("complex frequency algebra certifies both sinusoidal moments without taking a real part", () => {
  const z = ["Add", "s", 2],
    den = ["Add", power(z, 2), 9];
  for (const [op, n] of [
    ["Sin", 3],
    ["Cos", z],
  ]) {
    const src = laplace(mul(damp, [op, mul(3, "t")]));
    const s = checkedRequest({ ...src, premises: [roc] });
    assert.equal(s.assess(div(n, den)).status, "proven");
    assert.equal(s.assess(div(1, den)).status, "unchecked");
  }
  const src = eRequests.find((j) => j.index === 88).source;
  const s = checkedRequest(src),
    h = ["Add", "s", 1];
  const direct = div(
    ["Subtract", mul(6, power(h, 2)), 2],
    power(["Add", power(h, 2), 1], 3),
  );
  assert.equal(s.assess(direct).status, "proven");
  const badCommand = structuredClone(src.command);
  badCommand[2][2] = 1;
  assert.equal(checkedRequest({ ...src, command: badCommand }), undefined);
});
test("Si uses the analytic arctangent branch for complex s with positive real part", () => {
  const src = eRequests.find((j) => j.index === 94).source,
    s = checkedRequest(src);
  assert.deepEqual(s.assess(s.value).used, ["premise-1"]);
  assert.deepEqual(s.assess(div(["Arctan", div("s", 1)], "s")).open, [
    "sine_integral_frequency",
  ]);
  const general = checkedRequest({
    ...laplace(mul(damp, ["SinIntegral", mul(-3, "t")])),
    premises: [roc],
  });
  assert.equal(general.assess(general.value).status, "proven");
});
