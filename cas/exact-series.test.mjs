import test from "node:test";
import assert from "node:assert/strict";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
const source = (i) => eRequests.find((j) => j.index === i).source;
const cmd = (term, start) => ({
  command: ["Sum", term, ["Tuple", "n", start, "PositiveInfinity"]],
});
const div = (a, b) => ["Divide", a, b],
  mul = (a, b) => ["Multiply", a, b],
  sub = (a, b) => ["Subtract", a, b],
  pow = (a, b) => ["Power", a, b];
test("Euler harmonic sums separate the diagonal and remove the exact finite prefix", () => {
  const s = checkedRequest(source(25));
  assert.equal(s.assess(["Add", ["Zeta", 3], ["Zeta", 3]]).status, "proven");
  const term = structuredClone(source(25).command[1]);
  term[1][2][3] = sub("n", 1);
  const tail = checkedRequest(cmd(term, 4));
  assert.equal(tail.assess(sub(["Zeta", 3], div(5, 12))).status, "proven");
  assert.equal(tail.assess(["Zeta", 3]).status, "unchecked");
  term[1][2][1] = "n";
  assert.equal(checkedRequest(cmd(term, 1)), undefined);
});
test("odd beta moments follow the Fourier polynomial recursion", () => {
  const term = structuredClone(source(26).command[1]);
  term[2][2] = 5;
  const full = mul(div(5, 1536), pow("Pi", 5));
  const s = checkedRequest(cmd(mul(-2, term), 2));
  assert.equal(
    s.assess(mul(-2, sub(full, sub(1, div(1, 243))))).status,
    "proven",
  );
  assert.equal(s.assess(full).status, "unchecked");
  term[2][2] = 4;
  assert.equal(checkedRequest(cmd(term, 0)), undefined);
});
test("central binomial tails retain the radius and both endpoints", () => {
  const term = structuredClone(source(28).command[1]);
  const s = checkedRequest(cmd(term, 1));
  assert.equal(
    s.assess(mul(2, pow(["Arcsin", div(1, 2)], 2))).status,
    "proven",
  );
  term[1] = pow(4, "n");
  const endpoint = checkedRequest(cmd(term, 2));
  assert.equal(endpoint.assess(sub(div(pow("Pi", 2), 2), 2)).status, "proven");
  term[1] = pow(-4, "n");
  const negative = checkedRequest(cmd(term, 1));
  assert.equal(negative.assess(negative.value).status, "proven");
  assert.equal(negative.assess(div(pow("Pi", 2), 2)).status, "unchecked");
  term[1] = pow(5, "n");
  assert.equal(checkedRequest(cmd(term, 1)), undefined);
});
test("the dilogarithm reflection and alternating endpoint certify equivalent candidates", () => {
  const s = checkedRequest(source(31));
  assert.equal(s.assess(["PolyLog", 2, ["Rational", 1, 2]]).status, "proven");
  assert.equal(
    s.assess(["PolyLog", 3, ["Rational", 1, 2]]).status,
    "unchecked",
  );
  const term = div(pow(-1, "n"), pow("n", 2)),
    t = checkedRequest(cmd(term, 2));
  assert.equal(t.assess(sub(1, div(pow("Pi", 2), 12))).status, "proven");
  const q = div(pow(div(1, 3), "n"), pow("n", 2)),
    tail = checkedRequest(cmd(q, 3));
  assert.equal(
    tail.assess(sub(["PolyLog", 2, div(1, 3)], div(13, 36))).status,
    "proven",
  );
  assert.equal(checkedRequest(cmd(q, 0)), undefined);
  assert.equal(
    checkedRequest({ ...source(31), relation: "implies" }),
    undefined,
  );
});
