import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => structuredClone(eRequests.find((v) => v.index === i).source);
const mat = (a, b, c) => ["List", ["List", a, b], ["List", b, c]];
const q = (a, b) => ["Rational", a, b];
test("Lyapunov solutions bind the residual, uniqueness and exact principal minors", () => {
  const req = src(98),
    s = checkedRequest(req),
    P = mat(q(5, 4), q(1, 4), q(1, 4)),
    v = s.assess(P);
  assert.equal(v.status, "proven");
  assert.deepEqual(v.artifact.residual, ["0", "0", "0", "0"]);
  assert.deepEqual(v.artifact.leadingPrincipalMinors, ["5/4", "1/4"]);
  assert.equal(s.assess(mat(q(3, 2), q(1, 4), q(1, 4))).status, "unchecked");
  const nonsym = structuredClone(P);
  nonsym[2][1] = 0;
  assert.equal(s.assess(nonsym).status, "unchecked");
  req.problem.A[1][0] = -1;
  assert.equal(checkedRequest(req), undefined);
});
test("the Lyapunov linear operator can certify an indefinite solution but requires full rank", () => {
  const req = src(98),
    eqs = req.command[2][1][1];
  req.problem.A = [
    [-1, 0],
    [0, -2],
  ];
  req.problem.Q = [
    [2, 0],
    [0, -4],
  ];
  eqs.splice(
    1,
    3,
    ...[
      [-2, "p", 2],
      [-3, "q", 0],
      [-4, "r", -4],
    ].map(([m, x, b]) => ["Equal", ["Add", ["Multiply", m, x], b], 0]),
  );
  const s = checkedRequest(req);
  assert.equal(s.assess(mat(1, 0, -1)).artifact.positiveDefinite, false);
  req.problem.A[1][1] = 1;
  req.problem.Q[1][1] = 2;
  eqs[2] = ["Equal", 0, 0];
  eqs[3] = ["Equal", ["Add", ["Multiply", 2, "r"], 2], 0];
  assert.equal(checkedRequest(req), undefined);
});
test("zero Riccati residual is certified only on the requested positive definite branch", () => {
  const req = src(99),
    s = checkedRequest(req),
    rt = ["Sqrt", 3];
  assert.equal(
    s.assess(mat(["Divide", ["Sqrt", 12], 2], 1, rt)).status,
    "proven",
  );
  assert.deepEqual(s.assess(mat(["Negate", rt], 1, ["Negate", rt])).open, [
    "positive_definite_stabilizing_branch",
  ]);
  assert.deepEqual(s.assess(mat(rt, 1, 2)).open, ["riccati_residual"]);
  const change = src(99);
  change.command[2][1][2][1][1][0] = "GreaterEqual";
  assert.equal(checkedRequest(change), undefined);
  req.problem.Q[1][1] = -1;
  assert.equal(checkedRequest(req), undefined);
});
test("negative state coupling and a nondiagonal cost require the signed nested radical", () => {
  const req = src(99);
  req.problem.A[0][1] = -2;
  req.problem.Q = [
    [2, 1],
    [1, 3],
  ];
  const solve = req.command[2][1][1];
  solve[1] = [
    "List",
    ["Equal", ["Subtract", 2, ["Square", "q"]], 0],
    [
      "Equal",
      ["Subtract", ["Add", 1, ["Multiply", -2, "p"]], ["Multiply", "q", "r"]],
      0,
    ],
    [
      "Equal",
      ["Subtract", ["Add", 3, ["Multiply", -4, "q"]], ["Square", "r"]],
      0,
    ],
  ];
  const s = checkedRequest(req);
  const v = ["Sqrt", 2],
    w = ["Sqrt", ["Add", 3, ["Multiply", 4, v]]];
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(
    s.assess(
      mat(["Divide", ["Add", 1, ["Multiply", v, w]], 2], ["Negate", v], w),
    ).status,
    "proven",
  );
  assert.equal(s.assess(mat(1, v, w)).status, "unchecked");
});
