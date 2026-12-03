import test from "node:test";
import assert from "node:assert/strict";
import { quotientSeries } from "./quotient-series.ts";

test("the coefficient receipt binds the numerator, denominator and fixed anchors", () => {
  const f = [
    "Divide",
    1,
    [
      "Multiply",
      [
        "Add",
        "a",
        ["Multiply", "b", ["Exp", ["Add", "c", ["Multiply", "d", "x"]]]],
      ],
      "x",
    ],
  ];
  const s = quotientSeries(f, ["a", "b", "c", "d"]),
    v = s.value();
  assert.equal(s.assess(v).status, "proven");
  for (const [field, bad] of [
    [1, 2],
    [2, 1],
    [3, ["List", 0]],
    [4, "a"],
  ]) {
    const changed = structuredClone(v);
    changed[field] = bad;
    assert.equal(s.assess(changed).status, "unchecked");
  }
  assert.equal(quotientSeries(f, ["a", "b", "c"]), undefined);
  assert.equal(
    quotientSeries(["FormalDerivativeAt", -2, ["f", "x"]], []),
    undefined,
  );
});
