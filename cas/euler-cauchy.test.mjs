import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./factor.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";
const mul = (...xs) => ["Multiply", ...xs],
  add = (...xs) => ["Add", ...xs],
  power = (x, n) => ["Power", x, n];
const source = eRequests.find((j) => j.id === "E67").source,
  x = "x",
  t = ["Ln", x],
  x2 = power(x, 2);
test("Euler-Cauchy checks substitution, the admissible interval and both integration constants", () => {
  const study = checkedRequest(source),
    u = ["Divide", power(t, 3), 6];
  const candidate = mul(
    x2,
    add(u, mul(add("C1", "C2"), t), ["Subtract", "C1", "C2"]),
  );
  assert.equal(study.assess(candidate).status, "proven");
  assert.deepEqual(study.assess(candidate).artifact.domain, [
    "Greater",
    "x",
    0,
  ]);
  assert.deepEqual(study.post(candidate), [0]);
  assert.equal(study.assess(mul(x2, add(u, "C1"))).status, "unchecked");
  const bad = add(candidate, 1);
  assert.equal(study.assess(bad).status, "refuted");
  assert.deepEqual(study.post(bad), [4]);
  assert.equal(
    checkedRequest({ ...source, premises: [["NotEqual", "x", 2]] }),
    undefined,
  );
});
test("a scaled operator and different repeated root, forcing and bound variable", () => {
  const z = "v",
    y = ["f", z],
    d = ["D", y, z],
    dd = ["D", d, z],
    L = ["Ln", z];
  const lhs = add(mul(2, power(z, 2), dd), mul(-2, z, d), mul(2, y));
  const cmd = (rhs) => ["DSolve", ["List", ["Equal", lhs, rhs]], "f", z];
  const s = checkedRequest({ command: cmd(mul(12, z, power(L, 2))) });
  const solution = mul(z, add("C1", mul("C2", L), ["Divide", power(L, 4), 2]));
  assert.equal(s.assess(solution).status, "proven");
  const noLog = { command: cmd(z) };
  assert.equal(checkedRequest(noLog), undefined);
  assert.deepEqual(
    checkedRequest({ ...noLog, premises: [["Greater", z, 0]] }).assess(
      mul(z, add("C1", mul("C2", L), ["Divide", power(L, 2), 4])),
    ).used,
    ["premise-1"],
  );
  assert.equal(
    checkedRequest({ ...source, initial: [["Equal", ["y", 1], 0]] }),
    undefined,
  );
  assert.equal(
    checkedRequest({ ...source, domains: { x: "complex" } }),
    undefined,
  );
});
