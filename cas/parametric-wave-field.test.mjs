import test from "node:test";
import assert from "node:assert/strict";
import { parametricWaveField } from "./parametric-wave-field.ts";
import { integrate } from "./integrate.ts";
function evaluate(f, env) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return env[f];
  if (f[0] === "Which") return evaluate(f[evaluate(f[1], env) ? 2 : 4], env);
  const ops = {
    Equal: (a, b) => a === b,
    Add: (a, b) => a + b,
    Subtract: (a, b) => a - b,
    Multiply: (a, b) => a * b,
    Divide: (a, b) => a / b,
    Power: (a, b) => a ** b,
    Negate: (a) => -a,
    Sin: Math.sin,
    Cos: Math.cos,
    Tan: Math.tan,
    Cot: (x) => 1 / Math.tan(x),
    Sec: (x) => 1 / Math.cos(x),
    Csc: (x) => 1 / Math.sin(x),
    Sinh: Math.sinh,
    Cosh: Math.cosh,
    Arctan: Math.atan,
    Abs: Math.abs,
    Ln: Math.log,
    Sqrt: Math.sqrt,
  };
  return ops[f[0]](...f.slice(1).map((v) => evaluate(v, env)));
}
test("wave pullbacks differentiate through quadratic, affine, constant and stationary parameter strata", async () => {
  const phase = ["Multiply", "v", "x"],
    sin = ["Sin", phase],
    cos = ["Cos", phase],
    f = [
      "Divide",
      ["Power", cos, 3],
      [
        "Add",
        ["Add", "a", ["Multiply", "b", sin]],
        ["Multiply", "c", ["Power", sin, 2]],
      ],
    ];
  const params = ["a", "b", "c", "v"],
    plan = parametricWaveField(f, params),
    F = plan.value();
  const result = await integrate(f, { parameters: params });
  assert.equal(result.trace.summary.status, "valid");
  assert.equal(plan.assess(["Negate", F]).status, "unchecked");
  for (const [a, b, c, v] of [
    [2, 0, 1, 1],
    [1, 2, 1, -1],
    [-1, 0, 1, 1],
    [1, 2, 0, 1],
    [1, 0, 0, 1],
    [2, 1, 3, 0],
  ]) {
    for (const x of [0.3, Math.PI / 2]) {
      const at = (z) => evaluate(F, { a, b, c, v, x: z }),
        expected = evaluate(f, { a, b, c, v, x });
      if (!Number.isFinite(expected)) continue;
      assert.ok(
        Math.abs((at(x + 1e-5) - at(x - 1e-5)) / 2e-5 - expected) < 1e-6,
      );
    }
  }
});
test("hyperbolic descent has a real, regular Jacobian at the turning point", () => {
  const s = ["Sinh", "x"],
    c = ["Cosh", "x"],
    f = [
      "Divide",
      ["Power", s, 3],
      ["Add", "a", ["Multiply", "b", ["Power", c, 2]]],
    ],
    p = parametricWaveField(f, ["a", "b"]);
  const proof = p.assess(p.value());
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.artifact.coordinate, c);
  for (const x of [-0.7, 0, 0.7]) {
    const at = (z) => evaluate(p.value(), { a: 3, b: 2, x: z });
    assert.ok(
      Math.abs(
        (at(x + 1e-5) - at(x - 1e-5)) / 2e-5 - evaluate(f, { a: 3, b: 2, x }),
      ) < 1e-7,
    );
  }
});
test("pseudo-division over symbolic coefficients binds the leading-degree drop", () => {
  const cot = ["Cot", "x"],
    csc = ["Csc", "x"],
    p = parametricWaveField(
      ["Divide", ["Power", csc, 6], ["Add", "a", ["Multiply", "b", cot]]],
      ["a", "b"],
    );
  const proof = p.assess(p.value());
  assert.equal(proof.status, "proven");
  assert.ok(proof.artifact.coefficientProof.polynomialDivisions.length > 0);
  const map = { Cot: (x) => 1 / Math.tan(x), Csc: (x) => 1 / Math.sin(x) };
  for (const [a, b] of [
    [2, 0],
    [2, 1],
    [-3, 1],
    [0, 2],
  ]) {
    const x = 0.6,
      h = 1e-6,
      f = map.Csc(x) ** 6 / (a + b * map.Cot(x));
    const F = (z) => evaluate(p.value(), { x: z, a, b });
    assert.ok(
      Math.abs((F(x + h) - F(x - h)) / (2 * h) - f) < 1e-5 * (1 + Math.abs(f)),
    );
  }
});
