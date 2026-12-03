import test from "node:test";
import assert from "node:assert/strict";
import { logPolylogMoments } from "./log-polylog-moments.ts";

test("the weight derivative fixes the trilogarithm coefficient and the constant-phase case", () => {
  const f = [
    "Divide",
    [
      "Multiply",
      ["Ln", ["Multiply", "d", ["Power", "x", "m"]]],
      ["Arctanh", ["Multiply", "c", ["Power", "x", "n"]]],
    ],
    "x",
  ];
  const study = logPolylogMoments(f, ["c", "d", "m", "n"]);
  assert.ok(study);
  assert.equal(study.assess(study.value()).artifact.logarithmicSlope, "m");
  assert.ok(JSON.stringify(study.value()).includes('["PolyLog",3,'));
  assert.ok(JSON.stringify(study.value()).includes('["Equal","n",0]'));
  const altered = JSON.parse(
    JSON.stringify(study.value()).replaceAll('["PolyLog",3,', '["PolyLog",2,'),
  );
  assert.equal(study.assess(altered).status, "unchecked");
});
