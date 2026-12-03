import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const pinned = (i) => eRequests.find((row) => row.index === i).source;
const q = (n, d) => ["Rational", n, d];
const gamma = (n, d) => ["Gamma", q(n, d)];
const product = (l, r) => ({ command: ["Simplify", ["Multiply", l, r]] });
test("complementary gamma factors reduce by reflection with signed recurrence shifts", () => {
  const s = checkedRequest(pinned(93));
  assert.equal(
    s.assess(["Divide", ["Multiply", 2, "Pi"], ["Sqrt", 2]]).status,
    "proven",
  );
  assert.equal(s.assess(["Multiply", "Pi", ["Sqrt", 3]]).status, "unchecked");
  assert.equal(
    s.assess(["Divide", s.value, ["Subtract", 2, 2]]).status,
    "unchecked",
  );
  for (const [n, d, m, c] of [
    [1, 2, 1, 1],
    [5, 6, 1, 2],
    [-1, 4, 1, -4],
    [5, 4, 3, 0.25],
    [-1, 7, 1, -7],
    [1, 3, 2, 1],
  ]) {
    const t = checkedRequest(product(gamma(n, d), gamma(m, d)));
    const v = t.assess(t.value);
    assert.equal(v.status, "proven");
    if (d === 2 || d === 6)
      assert.equal(
        t.assess(c === 1 ? "Pi" : ["Multiply", c, "Pi"]).status,
        "proven",
      );
    if (d === 3)
      assert.equal(
        t.assess(["Divide", ["Multiply", 2, "Pi"], ["Sqrt", 3]]).status,
        "proven",
      );
    if (n === -1) assert.equal(v.artifact.recurrenceMultiplier, c);
  }
  assert.equal(checkedRequest(product(gamma(-1, 1), gamma(2, 1))), undefined);
  assert.equal(checkedRequest(product(gamma(1, 8), gamma(5, 8))), undefined);
});
test("half-argument dilogarithms and trilogarithms satisfy their separate exact identities", () => {
  const s = checkedRequest(pinned(96));
  assert.equal(s.assess(s.value).status, "proven");
  const l = ["Ln", 2],
    z = ["Zeta", 3];
  const alt = [
    "Divide",
    [
      "Add",
      ["Multiply", 21, z],
      ["Multiply", -12, ["Zeta", 2], l],
      ["Multiply", 4, ["Power", l, 3]],
    ],
    24,
  ];
  assert.equal(s.assess(alt).status, "proven");
  alt[1][3][1] = -4;
  assert.equal(s.assess(alt).status, "unchecked");
  assert.equal(s.assess(["PolyLog", 3, q(1, 2)]).status, "unchecked");
  const d = checkedRequest({
    command: ["Simplify", ["PolyLog", 2, q(-3, -6)]],
  });
  assert.equal(d.assess(d.value).status, "proven");
  assert.equal(d.assess(s.value).status, "unchecked");
  assert.equal(
    checkedRequest({ command: ["Simplify", ["PolyLog", 3, q(-1, 2)]] }),
    undefined,
  );
});
