import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const source = () =>
  structuredClone(eRequests.find((r) => r.index === 42).source);
test("substitution on a polynomial graph proves all complex lifts, including nonreal roots", () => {
  const req = source(),
    s = checkedRequest(req);
  assert.equal(s.value.length, 7);
  const a = s.assess(s.value);
  assert.equal(a.status, "proven");
  assert.deepEqual(a.artifact.eliminant, ["-1", "0", "1", "0", "0", "0", "1"]);
  const v = structuredClone(s.value);
  v[2] = v[1];
  assert.deepEqual(s.assess(v).open, ["all_complex_roots"]);
  const wrong = structuredClone(s.value);
  wrong[1][2] = 0;
  assert.deepEqual(s.assess(wrong).open, ["lifting_residual"]);
  const alt = structuredClone(s.value),
    alpha = alt[1][1];
  alt[1][2] = [
    "Add",
    alt[1][2],
    ["Subtract", ["Add", ["Power", alpha, 6], ["Power", alpha, 2]], 1],
  ];
  assert.equal(s.assess(alt).status, "proven");
  const bad = structuredClone(s.value);
  bad[1][1][1][1] = -2;
  assert.equal(s.assess(bad).status, "unchecked");
  req.command[2] = ["List", "y", "x"];
  const swapped = checkedRequest(req);
  assert.equal(swapped.assess(swapped.value).status, "proven");
  assert.equal(swapped.assess(s.value).status, "unchecked");
});
test("graph elimination requires a squarefree finite eliminant and the original complex domain", () => {
  const req = source();
  req.command[1][1] = ["Equal", ["Power", "x", 2], 0];
  assert.equal(checkedRequest(req), undefined);
  const real = { ...source(), domains: { x: "real", y: "real" } };
  assert.equal(checkedRequest(real), undefined);
  assert.equal(
    checkedRequest({ ...source(), requiredForm: "all roots in radicals" }),
    undefined,
  );
});
