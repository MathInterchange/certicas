import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { dRequests } from "../benchmarks/d-requests.mjs";
const get = (i) => checkedRequest(dRequests.find((q) => q.index === i).source);
test("polynomial basis checks both ideal inclusions on a MathJSON list", () => {
  const q = get(17);
  assert.equal(q.assess(q.value).status, "proven");
  assert.equal(q.assess(["List", 1]).status, "unchecked");
  assert.equal(q.assess(["List", ["Subtract", "x", "y"]]).status, "unchecked");
});
test("partial fractions bind the original poles and the exact sum", () => {
  const q = get(7);
  assert.equal(q.assess(q.value).status, "proven");
  assert.deepEqual(q.assess(q.value).artifact.excludedPoles, ["-1", "1"]);
  assert.equal(q.assess(["Add", q.value[1], q.value[1]]).status, "unchecked");
  assert.equal(
    q.assess(["Divide", 1, ["Subtract", "x", 3]]).status,
    "unchecked",
  );
});
test("conjugate factors certify the product including the leading coefficient", () => {
  for (const q of [
    get(18),
    checkedRequest({
      coefficientField: "ComplexNumbers",
      command: [
        "Factor",
        ["Add", ["Multiply", 2, ["Power", "z", 2]], 8],
        "z",
        "ImaginaryUnit",
      ],
    }),
  ]) {
    assert.equal(q.assess(q.value).status, "proven");
    assert.equal(
      q.assess(["Multiply", q.value[1], q.value[1]]).status,
      "unchecked",
    );
  }
});
