import test from "node:test";
import assert from "node:assert/strict";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
test("implicitization and minimality bind every eliminant and the original radical", () => {
  for (const id of [54, 59]) {
    const req = structuredClone(eRequests.find((v) => v.index === id).source),
      s = checkedRequest(req);
    assert.equal(s.assess(s.value).status, "proven");
    assert.equal(s.assess(["Negate", s.value]).status, "refuted");
    if (id === 59) {
      assert.equal(s.assess(s.value).artifact.multiquadratic.conjugates, 8);
      req.problem.number[1][1] = 7;
      assert.equal(checkedRequest(req), undefined);
    }
  }
});
test("functional decomposition admits affine changes to the inner factor", () => {
  const s = checkedRequest(eRequests.find((v) => v.index === 55).source);
  const [, g, h] = s.value;
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(s.assess(["Tuple", h, g]).status, "refuted");
  const shift = (f) =>
    f === "x"
      ? ["Divide", ["Subtract", "x", 1], 2]
      : Array.isArray(f)
        ? [f[0], ...f.slice(1).map(shift)]
        : f;
  assert.equal(
    s.assess(["Tuple", shift(g), ["Add", ["Multiply", 2, h], 1]]).status,
    "proven",
  );
  assert.equal(s.assess(["Tuple", "x", "x"]).status, "unchecked");
});
test("elimination retains free input parameters that cancel", () => {
  const s = checkedRequest({
    command: ["Resultant", ["Add", "t", "x"], 1, "t"],
  });
  assert.equal(s.assess(["Add", 1, ["Subtract", "x", "x"]]).status, "proven");
  assert.equal(s.assess("x").status, "refuted");
});
