import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
test("strict bounds determine the near-integer sign before and after shifting by one", () => {
  const req = structuredClone(eRequests.find((v) => v.index === 114).source);
  const s = checkedRequest(req),
    v = s.assess(s.value);
  assert.equal(v.status, "proven");
  assert.equal(v.artifact.sign, "negative");
  assert.equal(s.assess(0).status, "refuted");
  const [lo, hi] = v.artifact.interval.map((s) => s.split("/").map(BigInt));
  assert.ok(lo[0] * 10n ** 11n > -lo[1] && hi[0] < 0n);
  req.command[1][2].num = String(BigInt(req.command[1][2].num) - 1n);
  const shifted = checkedRequest(req);
  assert.equal(shifted.assess(shifted.value).artifact.sign, "positive");
  assert.equal(shifted.assess(s.value).status, "refuted");
});
