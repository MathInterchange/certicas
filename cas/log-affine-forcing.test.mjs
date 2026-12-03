import test from "node:test";
import assert from "node:assert/strict";
import { logAffineForcing } from "./log-affine-forcing.ts";
test("exponential-log forcing checks the intermediate power branch and real-component anchor", () => {
  const w = ["Power", ["Add", 1, "x"], "m"],
    phase = ["Add", 2, ["Multiply", 3, "x"]],
    inner = ["Power", ["Power", "F", phase], "n"];
  const f = ["Multiply", w, ["Ln", ["Add", "d", ["Multiply", "e", inner]]]],
    s = logAffineForcing(f, ["m", "F", "n", "d", "e"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(w).status, "unchecked");
  assert.equal(
    s.premises.filter((p) => JSON.parse(p.expression.source.text)[0] === "Less")
      .length,
    2,
  );
  assert.equal(
    logAffineForcing(
      [
        "Multiply",
        w,
        ["Ln", ["Add", 1, ["Multiply", 2, ["Exp", ["Power", "x", 2]]]]],
      ],
      ["m"],
    ),
    undefined,
  );
});
