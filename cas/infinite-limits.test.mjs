import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const limit = (f, x = "x") => ({
  command: ["Limit", ["Function", f, x], "PositiveInfinity"],
});
const mul = (a, b) => ["Multiply", a, b],
  div = (a, b) => ["Divide", a, b],
  add = (a, b) => ["Add", a, b],
  sub = (a, b) => ["Subtract", a, b],
  exp = (a) => ["Exp", a],
  pow = (a, b) => ["Power", a, b];
test("all five positive-tail limits check their exact constants and input domain", () => {
  for (const [i, v] of [
    [35, div(1, "ExponentialE")],
    [36, div(["Negate", "ExponentialE"], 2)],
    [37, -1],
    [39, 1],
    [41, 1],
  ]) {
    const s = checkedRequest(eRequests.find((r) => r.index === i).source);
    assert.equal(s.assess(v).status, "proven");
    assert.equal(s.assess(0).status, "unchecked");
    assert.equal(s.assess(["Divide", v, 0]).status, "unchecked");
  }
  const fact = limit(
    div(pow(["Factorial", add("n", -3)], div(1, "n")), "n"),
    "n",
  );
  assert.equal(checkedRequest(fact), undefined);
  assert.equal(
    checkedRequest({ ...fact, domains: { n: "integer" } }).assess(exp(-1))
      .status,
    "proven",
  );
  const ratio = (p) =>
    limit(
      div(
        ["Gamma", add("x", div(-1, 2))],
        mul(pow("x", p), ["Gamma", add("x", div(-3, 2))]),
      ),
    );
  assert.equal(checkedRequest(ratio(2)).assess(0).status, "proven");
  assert.equal(checkedRequest(ratio(1)).assess(1).status, "proven");
  assert.equal(checkedRequest(ratio(div(1, 2))), undefined);
});
test("tail arguments retain the scale, common exponent, and bounded real phase", () => {
  const x = "x",
    h = div(1, x),
    u = mul(2, x),
    v = add(3, h);
  const t = limit(mul(exp(u), sub(exp(add(v, exp(["Negate", u]))), exp(v))));
  assert.equal(checkedRequest(t).assess(exp(3)).status, "proven");
  t.command[1][1][1] = exp(["Negate", u]);
  assert.equal(checkedRequest(t), undefined);
  const p = limit(mul(x, sub(pow(add(1, div(2, x)), x), exp(2))));
  assert.equal(checkedRequest(p).assess(mul(-2, exp(2))).status, "proven");
  p.command[1][1][2][2] = exp(1);
  assert.equal(checkedRequest(p), undefined);
  const bounded = limit(div(add(["Cos", pow(x, 2)], mul(3, x)), mul(-2, x)));
  assert.equal(checkedRequest(bounded).assess(div(-3, 2)).status, "proven");
  assert.equal(
    checkedRequest({ ...bounded, domains: { x: "complex" } }),
    undefined,
  );
});

test("reciprocal substitution certifies a positive-tail power only with a finite real logarithm", () => {
  const v = limit(pow(add(1, div(-3, "x")), "x"));
  assert.equal(checkedRequest(v).assess(exp(-3)).status, "proven");
  assert.equal(
    checkedRequest(limit(div(pow("x", 3), add(pow("x", 3), 1)))).assess(1)
      .status,
    "proven",
  );
  assert.equal(
    checkedRequest(limit(pow(add(-1, div(1, "x")), "x"))),
    undefined,
  );
});
