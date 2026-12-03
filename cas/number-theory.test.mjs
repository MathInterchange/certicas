import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => structuredClone(eRequests.find((v) => v.index === i).source);
test("large integer expressions factor through the native splitter and independent primality proofs", async () => {
  const s = checkedRequest(src(82)),
    { value, raw } = await s.propose();
  assert.deepEqual(s.decodeNative(raw), value);
  const partial = { ...raw, factors: raw.factors.slice(1) };
  assert.equal(s.assess(s.decodeNative(partial)).status, "refuted");
  assert.throws(() => s.decodeNative({}), /archive/);
  const a = s.assess(value);
  assert.equal(a.status, "proven");
  for (const [, { num: p }] of value.slice(1))
    assert.ok(a.artifact.primality[p].p_minus_one);
  assert.equal(
    BigInt(raw.splits[0].factor) * BigInt(raw.splits[0].cofactor),
    2n ** 128n + 1n,
  );
  assert.equal(s.assess(["List", value[1]]).status, "refuted");
  assert.equal(
    s.assess(["List", ["Tuple", { num: "5.1" }, 1]]).status,
    "unchecked",
  );
  const t = checkedRequest({ command: ["FactorInteger", 360] });
  assert.equal(t.assess((await t.propose()).value).status, "proven");
});
test("Mersenne primality checks the exponent and terminal Lucas–Lehmer residue", () => {
  const cases = [
    [2, "True"],
    [5, "True"],
    [9, "False"],
    [11, "False"],
    [521, "True"],
  ];
  for (const [p, want] of cases) {
    const s = checkedRequest({
      command: ["IsPrime", ["Subtract", ["Power", 2, p], 1]],
    });
    assert.equal(s.value, want);
    assert.equal(s.assess(want).status, "proven");
    assert.notEqual(
      s.assess(want === "True" ? "False" : "True").status,
      "proven",
    );
  }
  assert.equal(checkedRequest({ command: ["IsPrime", 33] }), undefined);
});
test("integer logarithm witnesses verify by modular exponentiation, including negative exponents", () => {
  const req = src(84),
    s = checkedRequest(req);
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(s.relation, "integer_witness");
  assert.notEqual(s.assess(s.value + 1).status, "proven");
  req.command[1] = ["Equal", ["PowerMod", 2, "x", 7], 4];
  const t = checkedRequest(req);
  assert.equal(t.assess(-1).status, "proven");
  req.command[1][2] = 3;
  assert.equal(checkedRequest(req), undefined);
  assert.equal(
    checkedRequest({ ...src(84), relation: "complete_solution_set" }),
    undefined,
  );
});
