import test from "node:test";
import assert from "node:assert/strict";
import { integerInverseCoordinate } from "./integer-inverse-coordinate.ts";
test("each integer inverse-angle degree binds its own polynomial chart and result", () => {
  const f = ["Divide", ["Arctan", ["Power", "x", "n"]], ["Add", 1, "x"]],
    s = integerInverseCoordinate(f, ["n"]);
  const v = s.value(),
    proof = s.assess(v);
  assert.deepEqual(proof.artifact.degrees, [
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    ...[1, 3, 5, 7].map((k) => ["Divide", k, 2]),
  ]);
  assert.ok(JSON.stringify(v.at(-1)).includes("Sqrt"));
  const domain = JSON.parse(s.premises[0].expression.source.text);
  assert.deepEqual(
    domain.slice(1).map((t) => t[1]),
    proof.artifact.degrees.map((k) => ["Equal", "n", k]),
  );
  [v[2], v[4]] = [v[4], v[2]];
  assert.equal(s.assess(v).status, "unchecked");
});
