import test from "node:test";
import assert from "node:assert/strict";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
const original = eRequests.find((r) => r.index === 66).source;
const product = (a, b) => ["Multiply", a, b],
  exp = (q) => ["Exp", q];
test("the family includes zero and spans independent amplitudes and slopes", () => {
  const s = checkedRequest(original),
    v = s.assess(s.value);
  assert.equal(v.status, "proven");
  assert.equal(v.artifact.equationAdmitsZero, true);
  assert.deepEqual(s.assess(0).open, ["complete_solution_family"]);
  assert.deepEqual(s.assess(product("C1", exp(product("C1", "x")))).open, [
    "complete_solution_family",
  ]);
  const remapped = product(
    exp(["Add", 2, product(["Subtract", "C1", "C2"], "x")]),
    ["Add", "C1", "C2"],
  );
  assert.equal(s.assess(remapped).artifact.amplitudeSlopeDeterminant, "-2");
  assert.equal(s.assess(remapped).status, "proven");
  assert.deepEqual(s.post(s.value), [0]);
  assert.equal(s.assess(product("x", exp("x"))).status, "unchecked");
});
test("a scaled equation with polynomial forcing binds the whole phase", () => {
  const eq = structuredClone(original.equation),
    sq = ["Power", ["y", "x"], 2];
  eq[1] = product(3, eq[1]);
  eq[2] = ["Add", product(3, eq[2]), product(product(18, "x"), sq)];
  const command = ["DSolve", ["List", eq], "y", "x"],
    s = checkedRequest({ command });
  const candidate = product(
    "C1",
    exp(["Add", ["Power", "x", 3], product("C2", "x")]),
  );
  assert.equal(s.assess(candidate).status, "proven");
  assert.equal(s.assess(checkedRequest(original).value).status, "unchecked");
  assert.notDeepEqual(s.post(checkedRequest(original).value), [0]);
  assert.equal(checkedRequest({ ...original, command }), undefined);
  assert.equal(
    checkedRequest({ ...original, premises: [["Greater", "x", 0]] }),
    undefined,
  );
});
