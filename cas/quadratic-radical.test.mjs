import test from "node:test";
import assert from "node:assert/strict";
import { quadraticRadical } from "./quadratic-radical.ts";
import { integrate } from "./integrate.ts";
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
  Arcsin: Math.asin,
  Ln: Math.log,
};
function at(f, env) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return env[f];
  if (f[0] === "Which") return at(at(f[1], env) ? f[2] : f[4], env);
  return ops[f[0]](...f.slice(1).map((v) => at(v, env)));
}
test("Euler reduction differentiates on both outside intervals, at the double zero and for a vanishing leading coefficient", async () => {
  const q = [
    "Add",
    ["Add", "c", ["Multiply", "b", "x"]],
    ["Multiply", "a", ["Power", "x", 2]],
  ];
  for (const p of [-1, 1, 5]) {
    const f = ["Multiply", ["Add", 1, "x"], ["Power", q, ["Divide", p, 2]]],
      params = ["a", "b", "c"];
    const plan = quadraticRadical(f, params),
      F = plan.value();
    assert.equal(plan.assess(F).status, "proven");
    assert.equal(plan.assess(["Negate", F]).status, "unchecked");
    assert.equal(
      (await integrate(f, { parameters: params })).trace.summary.status,
      "valid",
    );
    for (const [a, b, c, x] of [
      [1, 0, -1, -1.7],
      [1, 0, -1, 1.3],
      [1, 2, 1, -1.6],
      [1, 2, 1, 0.6],
      [1, 0, 2, 0.4],
      [-1, 0.3, 2, 0.8],
      [0, 2, 1, 0.4],
      [0, 0, 1.5, 0.9],
      ...(p > 0 ? [[1, 2, 1, -1]] : []),
    ]) {
      const env = { a, b, c, x },
        h = 1e-5,
        d =
          (at(F, { ...env, x: x + h }) - at(F, { ...env, x: x - h })) / (2 * h);
      assert.ok(
        Math.abs(d - at(f, env)) < 1e-5 * (1 + Math.abs(d)),
        JSON.stringify([a, b, c, x, p, d]),
      );
    }
  }
  const hole = quadraticRadical(
    ["Divide", 1, ["Power", q, ["Divide", -1, 2]]],
    ["a", "b", "c"],
  );
  assert.match(hole.premises[0].expression.source.text, /"Greater",/);
});
