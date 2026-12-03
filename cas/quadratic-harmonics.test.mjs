import test from "node:test";
import assert from "node:assert/strict";
import { quadraticHarmonics } from "./quadratic-harmonics.ts";
test("quadratic harmonics bind each quadratic, affine and stationary term", () => {
  const f = [
      "Multiply",
      ["Power", "b", "x"],
      ["Add", 1, ["Sin", ["Multiply", "a", "x"]]],
    ],
    s = quadraticHarmonics(f, ["a", "b"]);
  assert.equal(s.assess(s.value()).artifact.harmonics.length, 3);
  assert.equal(s.assess(["Exp", "x"]).status, "unchecked");
  const q = quadraticHarmonics(["Cosh", ["Power", ["Ln", "x"], 2]], []);
  assert.ok(JSON.stringify(q.value()).includes("Hypergeometric1F1"));
  assert.ok(
    q.premises.some((p) => p.expression.source.text.includes('"Re","x"')),
  );
});
test("a logarithmic phase rejects independent occurrences of the integration variable", () => {
  const mixed = ["Sin", ["Add", ["Ln", "x"], "x"]];
  assert.equal(quadraticHarmonics(mixed, ["n"]), undefined);
  const extraFactor = [
    "Multiply",
    ["Power", ["Multiply", 2, "x", "x"], 3],
    ["Cosh", ["Power", ["Ln", "x"], 2]],
  ];
  assert.equal(quadraticHarmonics(extraFactor, []), undefined);
});
