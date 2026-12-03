import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const source = eRequests.find((r) => r.index === 65).source;
function substitute(v, f) {
  const next = f(v);
  if (next !== undefined) return next;
  return Array.isArray(v)
    ? [v[0], ...v.slice(1).map((a) => substitute(a, f))]
    : v;
}
function evaluate(v, scope) {
  if (typeof v === "number") return v;
  if (typeof v === "string") return scope[v];
  const [op, ...args] = v,
    [a, b] = args.map((f) => evaluate(f, scope));
  switch (op) {
    case "ConditionalExpression":
      return b ? a : NaN;
    case "NotEqual":
      return a !== b;
    case "Add":
      return a + b;
    case "Multiply":
      return a * b;
    case "Divide":
      return a / b;
    case "Power":
      return a ** b;
    case "Negate":
      return -a;
    case "Hypergeometric0F1": {
      let sum = 1,
        term = 1;
      for (let j = 1; j <= 75; j++) {
        term *= b / (j * (a + j - 1));
        sum += term;
      }
      return sum;
    }
    default:
      throw Error(op);
  }
}
test("Riccati solutions retain both projective directions and their poles", () => {
  const s = checkedRequest(source),
    v = s.value;
  assert.equal(s.assess(v).status, "proven");
  assert.equal(
    s.assess(
      substitute(v, (x) => (x === "C2" ? ["Add", "C1", "C2"] : undefined)),
    ).status,
    "proven",
  );
  assert.deepEqual(
    s.assess(substitute(v, (x) => (x === "C2" ? 0 : undefined))).open,
    ["complete_solution_family"],
  );
  assert.equal(s.assess(v[1]).status, "unchecked");
  const wrong = structuredClone(v);
  wrong[1][1] = wrong[1][1][1];
  assert.equal(s.assess(wrong).status, "unchecked");
  const wrongDomain = structuredClone(v);
  wrongDomain[2][1] = 1;
  assert.equal(s.assess(wrongDomain).status, "unchecked");
  assert.ok(Number.isNaN(evaluate(v, { x: 0, C1: 0, C2: 1 })));
  assert.equal(evaluate(v, { x: 0, C1: 2, C2: 1 }), -0.5);
  assert.ok(
    Number.isNaN(
      evaluate(s.post(substitute(v, (x) => (x === "C1" ? 0 : undefined)))[0], {
        x: 0,
      }),
    ),
  );
});
test("real monomial forcing and scaled quadratic terms satisfy independent residual samples", () => {
  for (const [n, a, q] of [
    [1, 1, 1],
    [2, 1, 1],
    [3, -2, 3],
    [6, 2, -1],
  ]) {
    const cmd = structuredClone(source.command),
      eq = cmd[1][1];
    eq[2] = [
      "Add",
      ["Multiply", q, ["Power", "x", n]],
      ["Multiply", a, ["Power", ["y", "x"], 2]],
    ];
    const s = checkedRequest({ command: cmd });
    assert.equal(s.assess(s.value).status, "proven");
    const y = (x) => evaluate(s.value, { x, C1: 2, C2: -0.4 });
    for (const x of [-0.6, 0, 0.4, 0.8]) {
      const h = 1e-5,
        D = (y(x + h) - y(x - h)) / (2 * h);
      assert.ok(Math.abs(D - a * y(x) ** 2 - q * x ** n) < 1e-8);
    }
  }
  assert.equal(
    checkedRequest({ ...source, initial: [["Equal", ["y", 1], 0]] }),
    undefined,
  );
  assert.equal(
    checkedRequest({ ...source, domains: { x: "complex" } }),
    undefined,
  );
});
