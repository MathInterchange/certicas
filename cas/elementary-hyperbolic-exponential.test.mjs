import test from "node:test";
import assert from "node:assert/strict";
import { elementaryHyperbolicExponential as solve } from "./elementary-hyperbolic-exponential.ts";
test("elementary hyperbolic reductions bind the phase and the principal acoth lip", () => {
  const a = ["Multiply", ["Exp", "x"], ["Arctan", ["Csch", "x"]]],
    s = solve(a, []);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(
    solve(["Multiply", ["Exp", ["Multiply", 2, "x"]], a[2]], []),
    undefined,
  );
  const r = solve(
    [
      "Divide",
      ["Sqrt", ["Subtract", 2, ["Divide", 2, "x"]]],
      ["Exp", ["Arccoth", "x"]],
    ],
    [],
  );
  assert.equal(r.complexVariable, false);
  assert.equal(r.assess(a).status, "unchecked");
  assert.ok(
    r.premises.some((p) =>
      p.expression.source.text.includes('"Im",["Arccoth"'),
    ),
  );
});
