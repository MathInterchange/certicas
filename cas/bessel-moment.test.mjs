import test from "node:test";
import assert from "node:assert/strict";
import { besselMoment } from "./bessel-moment.ts";
test("polynomial Bessel moments verify the recurrence of all differentiated coefficients", () => {
  for (const n of [0, 1, 4]) {
    const s = besselMoment([
      "Multiply",
      ["Power", "x", 2],
      ["BesselJ", n, ["Multiply", -3, "x"]],
    ]);
    const v = s.value();
    assert.equal(s.assess(["Add", 3, v]).status, "proven");
    const swap = structuredClone(v);
    [swap[2][2], swap[2][3]] = [swap[2][3], swap[2][2]];
    assert.equal(s.assess(swap).status, "proven");
    const wrong = structuredClone(v);
    wrong[2][1] = 15;
    assert.equal(s.assess(wrong).status, "unchecked");
    assert.equal(s.assess(["Multiply", 2, v]).status, "unchecked");
  }
});
