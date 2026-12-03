import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const limit = (f, x = "x", p = 0) => ({
  command: ["Limit", ["Function", f, x], p],
});
const div = (a, b) => ["Divide", a, b],
  pow = (a, b) => ["Power", a, b];
test("finite real limits use analytic remainders through the actual denominator order", () => {
  for (const [index, answer] of [
    [34, div(1, 30)],
    [38, div(-1, 3)],
    [40, ["Exp", div(-1, 6)]],
  ]) {
    const s = checkedRequest(eRequests.find((r) => r.index === index).source);
    assert.equal(s.assess(answer).status, "proven");
    assert.equal(s.assess(["Add", s.value, 1]).status, "unchecked");
    assert.equal(s.assess("unused").status, "unchecked");
  }
  const h = ["Subtract", "u", 3],
    sin = ["Sin", h],
    s = checkedRequest(limit(div(sin, h), "u", 3));
  assert.equal(s.assess(1).status, "proven");
  const log = ["Ln", div(sin, h)];
  assert.equal(
    checkedRequest(limit(div(log, pow(h, 2)), "u", 3)).assess(div(-1, 6))
      .status,
    "proven",
  );
});
test("finite jets leave poles, exhausted precision and nonpositive log bases unresolved", () => {
  for (const f of [
    div(1, "x"),
    div(1, ["Subtract", "x", "x"]),
    div(pow("x", 18), pow("x", 18)),
    pow(["Negate", div(["Sin", "x"], "x")], div(1, pow("x", 2))),
    ["Ln", "x"],
  ]) {
    assert.equal(checkedRequest(limit(f)), undefined);
  }
  assert.equal(
    checkedRequest({ ...limit("x"), domains: { x: "integer" } }),
    undefined,
  );
  assert.equal(
    checkedRequest({ ...limit("x"), relation: "implies" }),
    undefined,
  );
});
