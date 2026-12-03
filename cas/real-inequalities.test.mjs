import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => structuredClone(eRequests.find((r) => r.index === i).source);
const box = (a, b) => ["Interval", ["Open", a], ["Open", b]];
test("strict sign charts check endpoints, isolated holes and both unbounded cells", () => {
  const s = checkedRequest(src(47));
  assert.equal(s.assess(["Union", box(1, 2), box(-2, -1)]).status, "proven");
  const closed = ["Union", box(-2, -1), ["Interval", 1, ["Open", 2]]];
  assert.deepEqual(s.assess(closed).point, {
    x: { numerator: "1", denominator: "1" },
  });
  const req = src(47);
  req.command[1][1] = ["Negate", ["Square", "x"]];
  const puncture = checkedRequest(req);
  assert.equal(
    puncture.assess([
      "Union",
      box("NegativeInfinity", 0),
      box(0, "PositiveInfinity"),
    ]).status,
    "proven",
  );
  assert.equal(
    puncture.assess(box("NegativeInfinity", "PositiveInfinity")).status,
    "refuted",
  );
  req.command[1][1] = ["Subtract", ["Square", "x"], 2];
  assert.equal(checkedRequest(req), undefined);
  req.command[1][1] = 0;
  assert.equal(checkedRequest(req).assess("EmptySet").status, "proven");
});
test("distance sums and universally positive quadratics retain strictness and the quantified input", () => {
  const d = src(48),
    s = checkedRequest(d);
  assert.equal(s.assess(box(-3, 2)).status, "proven");
  d.command[1][2] = 3;
  assert.equal(checkedRequest(d).assess("EmptySet").status, "proven");
  const proof = src(49);
  const c = checkedRequest(proof);
  assert.equal(c.assess(box(-2, 2)).status, "proven");
  assert.equal(c.assess(["Interval", -2, 2]).status, "refuted");
  proof.problem[2][0] = "GreaterEqual";
  assert.equal(checkedRequest(proof), undefined);
  const mismatch = src(49);
  mismatch.problem[2][1] = "x";
  assert.equal(checkedRequest(mismatch), undefined);
});
test("cubic Hurwitz certificates derive the strict minors from the bound polynomial", () => {
  const req = src(97),
    s = checkedRequest(req);
  assert.equal(s.assess(box(-1, 8)).status, "proven");
  assert.deepEqual(s.assess(["Interval", -1, ["Open", 8]]).point, {
    k: { numerator: "-1", denominator: "1" },
  });
  assert.deepEqual(s.assess(["Interval", ["Open", -1], 8]).point, {
    k: { numerator: "8", denominator: "1" },
  });
  req.command[1][1][1] = ["Subtract", 8, "k"];
  assert.equal(checkedRequest(req).assess(s.value).status, "proven");
  req.command[1][1][1] = ["Subtract", 9, "k"];
  assert.equal(checkedRequest(req), undefined);
  const alt = src(97);
  alt.problem.polynomial = [
    "Add",
    ["Power", "s", 3],
    ["Multiply", 2, ["Power", "s", 2]],
    ["Multiply", 3, "s"],
    "k",
  ];
  alt.command[1] = [
    "List",
    ["Greater", "k", 0],
    ["Greater", ["Subtract", 6, "k"], 0],
  ];
  assert.equal(checkedRequest(alt).assess(box(0, 6)).status, "proven");
});
