import test from "node:test";
import assert from "node:assert/strict";
import { waveQuadraticRadical } from "./wave-quadratic-radical.ts";

function at(v, x, k) {
  if (typeof v === "number") return v;
  if (typeof v === "string") return v === "x" ? x : k;
  if (v[0] === "Which") return at(at(v[1], x, k) ? v[2] : v[4], x, k);
  const ops = {
    Equal: (a, b) => a === b,
    Greater: (a, b) => a > b,
    Add: (a, b) => a + b,
    Subtract: (a, b) => a - b,
    Multiply: (a, b) => a * b,
    Divide: (a, b) => a / b,
    Power: (a, b) => a ** b,
    Negate: (a) => -a,
    Sqrt: Math.sqrt,
    Ln: Math.log,
    Arcsin: Math.asin,
    Sin: Math.sin,
    Cos: Math.cos,
    Sinh: Math.sinh,
    Cosh: Math.cosh,
    Tan: Math.tan,
    Cot: (a) => 1 / Math.tan(a),
  };
  return ops[v[0]](...v.slice(1).map((a) => at(a, x, k)));
}
test("the Euler pullback differentiates on both sides of turning points and on separated wave intervals", () => {
  for (const head of ["Sin", "Cos", "Tan", "Cot", "Sinh", "Cosh"]) {
    const w = [head, ["Add", 1, ["Multiply", "k", "x"]]];
    const tangent = ["Tan", "Cot"].includes(head);
    const q = ["Add", 3, ["Power", w, tangent ? 4 : 2]];
    const f = ["Divide", tangent ? w : ["Power", w, 3], ["Sqrt", q]];
    const plan = waveQuadraticRadical(f, ["k"]);
    assert.equal(plan.assess(plan.value()).status, "proven");
    assert.equal(plan.assess(["Negate", plan.value()]).status, "unchecked");
    for (const k of [0, -1, 2])
      for (const x of [-1.4, -0.4, 0.2, 1.3]) {
        const h = 1e-6,
          d =
            (at(plan.value(), x + h, k) - at(plan.value(), x - h, k)) / (2 * h),
          expected = at(f, x, k);
        assert.ok(
          Math.abs(d - expected) < 1e-6 * (1 + Math.abs(expected)),
          JSON.stringify({ head, k, x, d, expected }),
        );
      }
  }
});
