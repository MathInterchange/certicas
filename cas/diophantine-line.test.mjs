import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
const request = (a, b, c) => ({
  command: [
    "Solve",
    ["Equal", ["Add", ["Multiply", a, "x"], ["Multiply", b, "y"]], c],
    ["List", "x", "y"],
  ],
  domains: { y: "integer", x: "integer" },
  relation: "complete_solution_set",
});
test("integer line certificates require a primitive generator and check solvability", () => {
  for (const [a, b, c] of [
    [21, 28, 7],
    [-6, 9, 15],
    [0, -3, 9],
    [7, 0, 14],
  ]) {
    const s = checkedRequest(request(a, b, c));
    assert.equal(s.assess(s.value).status, "proven");
    const scaled = structuredClone(s.value);
    for (const f of scaled[1][1].slice(1)) f[2] = ["Multiply", 2, f[2]];
    assert.equal(s.assess(scaled).status, "unchecked");
  }
  const none = checkedRequest(request(4, 6, 3));
  assert.deepEqual(none.value, ["Set"]);
  assert.equal(none.assess(none.value).status, "proven");
});
