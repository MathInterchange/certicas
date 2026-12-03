import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const source = () =>
  structuredClone(eRequests.find((r) => r.index === 43).source);
test("radical certification requires every fifth-root branch and both matching coefficients", () => {
  const req = source(),
    s = checkedRequest(req),
    v = s.assess(s.value);
  assert.equal(v.status, "proven");
  assert.deepEqual(v.artifact.covered, [0, 1, 2, 3, 4]);
  assert.equal(v.artifact.discriminant, "64000000");
  const [, ...all] = s.value;
  assert.equal(s.assess(["List", ...all.toReversed()]).status, "proven");
  assert.equal(s.assess(["List", ...all.slice(1), all[1]]).status, "unchecked");
  assert.equal(
    s.assess(["Set", ["Negate", all[0]], ...all.slice(1)]).status,
    "unchecked",
  );
  assert.equal(s.assess(["Set", 0.12345, ...all.slice(1)]).status, "unchecked");
  req.command[1][1] = ["Add", ["Power", "x", 5], ["Multiply", -80, "x"], 384];
  const scaled = checkedRequest(req);
  assert.equal(scaled.assess(scaled.value).status, "proven");
  assert.equal(scaled.assess(s.value).status, "unchecked");
  req.command[1][1][3] = 383;
  assert.equal(checkedRequest(req), undefined);
});
test("a separate rational parameter pair produces the second solvable trinomial", () => {
  const req = source();
  req.command[1][1] = ["Add", ["Power", "x", 5], ["Multiply", 15, "x"], 12];
  const s = checkedRequest(req),
    a = s.assess(s.value);
  assert.equal(a.status, "proven");
  assert.equal(a.artifact.epsilon, -1);
  assert.equal(a.artifact.c, "4/3");
  assert.equal(checkedRequest({ ...req, domains: { x: "real" } }), undefined);
});
