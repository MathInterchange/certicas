import test from "node:test";
import assert from "node:assert/strict";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
test("principal square and cube roots reconstruct the isolated radical with its sign", () => {
  for (const id of [56, 57, 108, 109]) {
    const req = eRequests.find((v) => v.index === id).source,
      s = checkedRequest(req);
    assert.equal(s.assess(0).status, "proven", String(id));
    assert.equal(s.assess(1).status, "refuted");
  }
  const sqrt2 = ["Sqrt", 2],
    inner = ["Sqrt", ["Add", 3, ["Multiply", 2, sqrt2]]];
  assert.notEqual(
    checkedRequest({
      command: ["Simplify", ["Add", inner, ["Add", 1, sqrt2]]],
    })?.assess(0).status,
    "proven",
  );
});
test("tiny nonzero exact remainders survive radical cancellation", () => {
  const s = checkedRequest(eRequests.find((v) => v.index === 113).source);
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(s.assess(["Rational", 1, { num: "1e+30" }]).status, "proven");
  assert.equal(s.assess(["Rational", 1, { num: "1e+29" }]).status, "refuted");
  assert.equal(
    s.assess(["Rational", 1, { num: "1e+30junk" }]).status,
    "unchecked",
  );
  assert.equal(s.assess(0).status, "refuted");
});
