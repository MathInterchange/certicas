import test from "node:test";
import assert from "node:assert/strict";
import { oddWavePower } from "./odd-wave-power.ts";
import { integrate } from "./integrate.ts";
const ops = {
  Equal: (a, b) => a === b,
  Add: (a, b) => a + b,
  Negate: (a) => -a,
  Multiply: (a, b) => a * b,
  Divide: (a, b) => a / b,
  Power: (a, b) => a ** b,
  Sin: Math.sin,
  Cos: Math.cos,
  Sinh: Math.sinh,
  Cosh: Math.cosh,
  Ln: Math.log,
};
function at(f, env) {
  if (typeof f !== "object") return typeof f === "number" ? f : env[f];
  if (f[0] === "Which") return at(at(f[1], env) ? f[2] : f[4], env);
  return ops[f[0]](...f.slice(1).map((a) => at(a, env)));
}
test("odd transverse factors integrate real powers on the circle and hyperbola", async () => {
  for (const [w, z] of [
    ["Sin", "Cos"],
    ["Cos", "Sin"],
    ["Sinh", "Cosh"],
    ["Cosh", "Sinh"],
  ]) {
    const t = ["Multiply", "c", "x"],
      u = ["Add", "a", ["Multiply", "b", [w, t]]];
    const f = ["Multiply", ["Power", [z, t], 5], ["Power", u, "m"]];
    const plan = oddWavePower(f, ["a", "b", "c", "m"]),
      F = plan.value();
    assert.equal(plan.assess(F).status, "proven");
    assert.equal(plan.assess(["Negate", F]).status, "unchecked");
    for (const [a, b, c, m] of [
      [2, -0.5, 1.3, 1.5],
      [-3, 1, 1, -1],
      [2, 1, -1, -3],
      [2, 0, 2, -1],
      [2, 1, 0, 1.5],
    ]) {
      const env = { a, b, c, m },
        x = -0.3,
        h = 1e-5,
        val = (F, x) => at(F, { ...env, x });
      const deriv = (val(F, x + h) - val(F, x - h)) / (2 * h),
        expected = val(f, x);
      assert.ok(Math.abs(deriv - expected) < 1e-6 * (1 + Math.abs(expected)));
    }
    assert.equal(
      (await integrate(f, { parameters: ["a", "b", "c", "m"] })).trace.summary
        .status,
      "valid",
    );
  }
});
