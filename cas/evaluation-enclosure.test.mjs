import test from "node:test";
import assert from "node:assert/strict";
import { checkEvaluation } from "./evaluation-enclosure.ts";
test("enclosures use both archived numbers and the exact binary inputs", () => {
  for (const x of [-120.25, -3.14, -1, 0, 1.57, 6.28, 1e16]) {
    for (const h of ["Sin", "Cos"]) {
      const y = Math[h.toLowerCase()](x);
      assert.equal(checkEvaluation([h, "x"], { x }, y, y).status, "proven");
      assert.equal(
        checkEvaluation([h, "x"], { x }, { num: String(y + 1) }, y).status,
        "refuted",
      );
      assert.equal(
        checkEvaluation([h, "x"], { x }, y, y + 1).status,
        "refuted",
      );
    }
  }
  assert.equal(checkEvaluation(["Divide", 1, 0], {}, 0, 0).status, "unchecked");
});
