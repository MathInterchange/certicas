import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const pinned = (i) =>
  structuredClone(eRequests.find((r) => r.index === i).source);
test("a complete real inverse requires a covered sign and the correct Lambert branch", () => {
  const req = pinned(45),
    s = checkedRequest(req);
  assert.equal(s.relation, "complete_solution_set");
  assert.equal(
    s.assess(["List", ["LambertW", ["Divide", 4, 2]]]).status,
    "proven",
  );
  assert.equal(s.assess(["Set", ["LambertW", -1, 2]]).status, "unchecked");
  assert.equal(s.assess(null).status, "unchecked");
  assert.equal(s.assess(["Set", { num: "0.852605502" }]).status, "unchecked");
  assert.equal(
    checkedRequest({ ...req, domains: { x: "complex" } }),
    undefined,
  );
  req.command[1][2] = 0;
  assert.equal(checkedRequest(req).assess(["Set", 0]).status, "proven");
  req.command[1][2] = -0.1;
  assert.equal(checkedRequest(req), undefined);
});
test("completeness for symmetric triples includes every ordering with multiplicities", () => {
  const req = pinned(46),
    s = checkedRequest(req),
    [, ...all] = s.value;
  assert.equal(all.length, 6);
  assert.equal(s.assess(["List", ...all.toReversed()]).status, "proven");
  assert.equal(s.assess(["List", ...all.slice(1), all[1]]).status, "unchecked");
  assert.equal(
    s.assess(["Set", ["Tuple", 1, 3, 3], ...all]).status,
    "unchecked",
  );
  // Elementary coefficients of (t−1)^2(t−2).
  for (const [i, c] of [4, 5, 2].entries()) req.command[1][i + 1][2] = c;
  const rep = checkedRequest(req);
  assert.equal(rep.value.length, 4);
  assert.equal(rep.assess(rep.value).status, "proven");
  req.command[1][2] = req.command[1][1];
  assert.equal(checkedRequest(req), undefined);
});
