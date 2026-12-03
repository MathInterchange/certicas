import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => eRequests.find((j) => j.index === i).source;
const mul = (a, b) => ["Multiply", a, b],
  sq = (x) => ["Power", x, 2];
test("Lambert W inverse jets are checked by composition up to the submitted order", () => {
  const s = checkedRequest(src(91));
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(
    s.assess(["Add", s.value, ["Power", "x", 6]]).status,
    "unchecked",
  );
  assert.equal(
    s.assess(["Add", s.value, sq("x")]).artifact.residual.length > 0,
    true,
  );
  const command = [
    "Normal",
    ["Series", ["LambertW", ["Add", "u", sq("u")]], "u", 0, 3],
  ];
  const composed = checkedRequest({ command });
  assert.equal(
    composed.assess(["Subtract", "u", ["Divide", ["Power", "u", 3], 2]]).status,
    "proven",
  );
  for (const n of [0, 1, 9, 20]) {
    command[1][4] = n;
    const series = checkedRequest({ command });
    assert.equal(series.assess(series.value).status, "proven");
  }
  assert.equal(
    checkedRequest({ command, requiredForm: "polynomial through degree five" }),
    undefined,
  );
});
test("the logarithmic Gauss reduction preserves the removable origin and all regular points", () => {
  const s = checkedRequest(src(92)),
    log = ["Ln", ["Subtract", 1, "x"]];
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(s.assess(["Divide", ["Negate", log], "x"]).status, "refuted");
  const wrong = structuredClone(s.value);
  wrong[2] = 0;
  assert.deepEqual(s.assess(wrong).point, {
    x: { numerator: "0", denominator: "1" },
  });
  const g = checkedRequest({
    command: ["Simplify", ["Hypergeometric2F1", 3, 1, 4, "z"]],
    domains: { z: "real" },
  });
  assert.equal(g.assess(g.value).status, "proven");
  const hole = structuredClone(g.value),
    extra = ["Subtract", "z", 2];
  hole[4] = ["Divide", mul(hole[4][1], extra), mul(hole[4][2], extra)];
  assert.equal(g.assess(hole).status, "unchecked");
  assert.equal(
    checkedRequest({
      command: ["Simplify", ["Hypergeometric2F1", 3, 1, 5, "z"]],
    }),
    undefined,
  );
});
