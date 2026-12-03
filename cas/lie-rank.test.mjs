import assert from "node:assert/strict";
import test from "node:test";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
const src = () =>
  structuredClone(eRequests.find((v) => v.index === 100).source);
test("the unicycle bracket spans globally, including headings where one trigonometric component vanishes", () => {
  const req = src(),
    s = checkedRequest(req);
  assert.equal(s.assess(3).artifact.determinant, "1");
  assert.equal(s.assess(2).status, "unchecked");
  const m = req.command[1];
  m[1][3] = ["Sin", "theta"];
  m[2][3] = ["Negate", ["Cos", "theta"]];
  m[3][3] = 0;
  assert.equal(checkedRequest(req).assess(3).status, "proven");
  m[2][3] = ["Cos", "theta"];
  assert.equal(checkedRequest(req), undefined);
});
test("a polynomial distribution needs a global maximal minor for this certificate", () => {
  const req = src();
  req.problem.coordinates = ["x", "y", "z"];
  req.problem.vectorFields = [
    [1, 0, 0],
    [0, 1, "x"],
  ];
  req.command = [
    "MatrixRank",
    ["List", ["List", 1, 0, 0], ["List", 0, 1, 0], ["List", 0, "x", 1]],
  ];
  assert.equal(checkedRequest(req).assess(3).status, "proven");
  req.problem.vectorFields[1][2] = ["Square", "x"];
  req.command[1][3] = ["List", 0, ["Square", "x"], ["Multiply", 2, "x"]];
  assert.equal(checkedRequest(req), undefined);
});
