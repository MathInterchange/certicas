import test from "node:test";
import assert from "node:assert/strict";
import { weightedWavePowers } from "./weighted-wave-powers.ts";
import { logPolylogLadder } from "./log-polylog-ladder.ts";
test("integer logarithmic harmonics carry the resonance and exponent guard", () => {
  const f = [
    "Power",
    ["Cos", ["Ln", ["Multiply", "c", ["Power", "x", "n"]]]],
    "p",
  ];
  const s = weightedWavePowers(f, ["c", "n", "p"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.ok(JSON.stringify(s.value()).includes("Which"));
  assert.ok(
    s.premises.some((p) => p.expression.source.text.includes("Integers")),
  );
  assert.equal(s.assess(f).status, "unchecked");
});
test("the exponential coordinate keeps a noninteger hyperbolic wave power", () => {
  const f = [
    "Multiply",
    ["Exp", "x"],
    ["Power", ["Sinh", ["Add", 2, "x"]], "p"],
  ];
  const s = weightedWavePowers(f, ["p"]);
  assert.ok(JSON.stringify(s.value()).includes("PolynomialLauricellaMoment"));
  assert.ok(
    !s.premises.some((p) => p.expression.source.text.includes("Integers")),
  );
  assert.equal(s.assess(f).status, "unchecked");
});
test("the polylogarithm recurrence binds both slopes and the last index", () => {
  const f = [
    "Divide",
    [
      "Multiply",
      ["Power", ["Ln", "x"], 4],
      ["Ln", ["Add", 1, ["Power", "x", "n"]]],
    ],
    "x",
  ];
  const s = logPolylogLadder(f, ["n"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.ok(JSON.stringify(s.value()).includes("PolyLog"));
  assert.equal(s.assess(f).status, "unchecked");
});
