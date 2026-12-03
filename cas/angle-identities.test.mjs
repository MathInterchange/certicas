import test from "node:test";
import assert from "node:assert/strict";
import { angleIdentity } from "./angle-identities.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
const request = (i) =>
  structuredClone(eRequests.find((v) => v.index === i).source);
test("multiple-angle quotients retain both poles from the original expression", () => {
  const s = checkedRequest(request(60));
  assert.equal(s.value, 0);
  assert.deepEqual(s.assess(0).artifact.nonzero, [
    ["Sin", "x"],
    ["Cos", "x"],
  ]);
  assert.equal(s.assess(0).status, "proven");
  assert.deepEqual(s.assess(1).point, {
    x: { numerator: "1", denominator: "1" },
  });
  const other = request(60);
  other.command[1][1][1][1][1][1] = 5;
  assert.notEqual(checkedRequest(other)?.assess(0).status, "proven");
});
test("principal inverse cosine uses both endpoint premises in either order", () => {
  const req = request(62);
  for (const premises of [req.premises, [...req.premises].reverse()]) {
    const s = checkedRequest({ ...req, premises });
    assert.equal(s.value, 0);
    assert.deepEqual(s.assess(0).used, ["premise-1", "premise-2"]);
    assert.deepEqual(s.assess(1).point, {
      x: { numerator: "4", denominator: "1" },
    });
  }
  assert.notEqual(
    checkedRequest({ ...req, premises: req.premises.slice(1) })?.assess(0)
      .status,
    "proven",
  );
  req.premises[0][2] = 0;
  assert.notEqual(checkedRequest(req)?.assess(0).status, "proven");
});

test("integer multiple-angle cancellation also holds for complex arguments", () => {
  const sin = (u) => ["Sin", u],
    cos = (u) => ["Cos", u],
    twice = ["Multiply", 2, "z"];
  const f = ["Subtract", sin(twice), ["Multiply", 2, sin("z"), cos("z")]];
  const q = angleIdentity({ command: ["Simplify", f] });
  assert.equal(q.assess(0).status, "proven");
  assert.equal(q.assess(1).status, "refuted");
  assert.equal(q.domains.z, "complex");
  assert.equal(
    angleIdentity({
      command: ["Simplify", ["Subtract", sin(twice), sin("x")]],
    }),
    undefined,
  );
});
