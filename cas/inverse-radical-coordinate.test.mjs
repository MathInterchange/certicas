import test from "node:test";
import assert from "node:assert/strict";
import { inverseRadicalCoordinate } from "./inverse-radical-coordinate.ts";
import { integrate } from "./integrate.ts";
const q = (v) => ["Power", v, 2],
  power = (v, p) => ["Power", v, p];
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
  Sin: Math.sin,
  Cos: Math.cos,
  Arcsin: Math.asin,
  Ln: Math.log,
};
function evaluate(v, env) {
  if (typeof v === "number") return v;
  if (typeof v === "string") return env[v];
  if (v[0] === "Which") return evaluate(evaluate(v[1], env) ? v[2] : v[4], env);
  if (!ops[v[0]]) throw Error(v[0]);
  return ops[v[0]](...v.slice(1).map((a) => evaluate(a, env)));
}
test("principal Jacobian retains the sign of a negative divisor and handles zero slope", async () => {
  const arc = ["Arcsin", ["Divide", "x", "a"]],
    reciprocal = [
      "Divide",
      power(arc, ["Divide", 3, 2]),
      ["Sqrt", ["Subtract", q("a"), q("x")]],
    ];
  const direct = [
    "Multiply",
    ["Sqrt", ["Subtract", "c", ["Multiply", "c", q(["Multiply", "a", "x"])]]],
    power(["Arcsin", ["Multiply", "a", "x"]], 3),
  ];
  for (const [f, a, c, x] of [
    [reciprocal, -2, 1, -0.4],
    [reciprocal, 2, 1, 0.4],
    [direct, -2, 3, 0.2],
    [direct, 0, 3, -2],
    [direct, 2, 0, 0.2],
  ]) {
    const plan = inverseRadicalCoordinate(f, ["a", "c"]),
      F = plan.value();
    assert.equal(plan.assess(F).status, "proven");
    assert.equal(plan.assess(["Negate", F]).status, "unchecked");
    const at = (z) => evaluate(F, { x: z, a, c }),
      h = 1e-5;
    assert.ok(
      Math.abs((at(x + h) - at(x - h)) / (2 * h) - evaluate(f, { x, a, c })) <
        1e-7,
    );
    assert.equal(
      (await integrate(f, { parameters: ["a", "c"] })).trace.summary.status,
      "valid",
    );
  }
  assert.equal(
    inverseRadicalCoordinate(
      ["Divide", arc, ["Sqrt", ["Add", q("a"), q("x")]]],
      ["a"],
    ),
    undefined,
  );
});
