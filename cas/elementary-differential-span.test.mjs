import test from "node:test";
import assert from "node:assert/strict";
import { elementaryDifferentialSpan } from "./elementary-differential-span.ts";
test("differential columns retain the input divisor and bind the reconstructed combination", () => {
  const z = ["Exp", "x"],
    u = ["Add", z, 4];
  const f = [
    "Divide",
    ["Subtract", u, ["Multiply", "x", z]],
    ["Add", ["Add", ["Power", z, 2], ["Multiply", 8, z]], 16],
  ];
  const s = elementaryDifferentialSpan(f, []);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(["Divide", 1, u]).status, "unchecked");
  assert.ok(
    s.premises.some((p) => p.expression.source.text.includes('"NotEqual"')),
  );
});
