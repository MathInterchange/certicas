import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
test("cyclotomic evaluation proves rational-angle trigonometric cancellations", () => {
  for (const id of [58, 112]) {
    const s = checkedRequest(eRequests.find((v) => v.index === id).source);
    assert.equal(s.assess(0).status, "proven");
    assert.equal(s.assess(1).status, "refuted");
  }
  const s = checkedRequest({
    command: ["Simplify", ["Sin", ["Divide", ["Negate", "Pi"], 2]]],
  });
  assert.equal(s.assess(-1).status, "proven");
});
test("logarithms combine only on positive rational arguments", () => {
  for (const id of [110, 111])
    assert.equal(
      checkedRequest(eRequests.find((v) => v.index === id).source).assess(0)
        .status,
      "proven",
    );
  const s = checkedRequest({
    command: ["Simplify", ["Subtract", ["Multiply", 2, ["Ln", 3]], ["Ln", 9]]],
  });
  assert.equal(s.assess(0).status, "proven");
  assert.notEqual(
    checkedRequest({
      command: ["Simplify", ["Subtract", ["Ln", -1], ["Ln", -1]]],
    })?.assess(0).status,
    "proven",
  );
});
