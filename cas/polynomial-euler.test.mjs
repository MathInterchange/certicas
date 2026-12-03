import test from "node:test";
import assert from "node:assert/strict";
import { polynomialEuler } from "./polynomial-euler.ts";
test("polynomial Lauricella factors retain logarithms, inverse phases and weights", () => {
  for (const f of [
    ["Multiply", ["Arctan", "x"], ["Ln", ["Add", 1, ["Power", "x", 2]]]],
    ["Exp", ["Multiply", "n", ["Arctan", "x"]]],
    ["Divide", ["Sqrt", ["Add", 3, ["Power", "x", 4]]], ["Add", 1, "x"]],
  ]) {
    const p = polynomialEuler(f, ["n"]);
    assert.equal(p.assess(p.value()).status, "proven");
    assert.equal(p.assess(0).status, "unchecked");
    assert.ok(
      p.premises.every(
        (g) =>
          JSON.parse(g.expression.source.text)[0] === "EulerPolynomialChart",
      ),
    );
  }
  assert.equal(
    polynomialEuler(["Power", ["Ln", "x"], ["Divide", -1, 2]], []),
    undefined,
  );
});
test("a negative real radicand transfers its principal phase to the real component", () => {
  const p = polynomialEuler(
    ["Divide", 1, ["Sqrt", ["Subtract", -1, ["Power", "x", 2]]]],
    [],
  );
  assert.equal(p.complexVariable, false);
  assert.ok(JSON.stringify(p.value()).includes("ImaginaryUnit"));
});
test("a common symbolic power restores the Jacobian and binds the transformed orders", async () => {
  const { eulerPowerCoordinate } = await import("./euler-power-coordinate.ts");
  const t = ["Power", "x", "n"],
    f = [
      "Divide",
      1,
      ["Add", 1, ["Add", t, ["Power", "x", ["Multiply", 2, "n"]]]],
    ];
  const p = eulerPowerCoordinate(f, ["n"]);
  assert.equal(p.assess(p.value()).status, "proven");
  assert.deepEqual(p.assess(p.value()).artifact.coordinate, t);
  assert.equal(p.assess(p.value()[1]).status, "unchecked");
});
test("reflecting an integer-order numerator preserves its complex chart", () => {
  const f = [
    "Divide",
    ["Subtract", "x", 1],
    ["Sqrt", ["Add", 1, ["Power", "x", 4]]],
  ];
  const p = polynomialEuler(f, []);
  assert.equal(p.complexVariable, true);
  assert.equal(p.assess(p.value()).status, "proven");
});
