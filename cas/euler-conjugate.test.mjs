import test from "node:test";
import assert from "node:assert/strict";
import { eulerConjugate } from "./euler-conjugate.ts";
test("Euler conjugate checks the quadratic differential identity and logarithmic resonance", () => {
  const u = ["Multiply", 2, "x"],
    root = ["Sqrt", ["Add", "b", ["Power", u, 2]]];
  const f = ["Divide", ["Power", ["Add", u, root], "a"], root],
    s = eulerConjugate(f, ["a", "b"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(f).status, "unchecked");
  const wrong = structuredClone(f);
  wrong[1][1][1] = "x";
  assert.equal(eulerConjugate(wrong, ["a", "b"]), undefined);
});
test("the reciprocal inverse hyperbolic monomial retains the exact order", () => {
  const f = [
    "Divide",
    ["Exp", ["Arccsch", ["Multiply", "a", ["Power", "x", "n"]]]],
    "x",
  ];
  const s = eulerConjugate(f, ["a", "n"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.value()[2], "n");
  assert.equal(s.assess(0).status, "unchecked");
});
