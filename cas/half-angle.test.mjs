import test from "node:test";
import assert from "node:assert/strict";
import { rationalWave } from "./half-angle.ts";
import { integrate } from "./integrate.ts";
const op = (name, a, b) => [name, a, b];
function evaluate(f, values) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return values[f];
  const [h, a, b] = f,
    u = evaluate(a, values);
  if (h === "Which") return evaluate(u ? b : f[4], values);
  const v = b === undefined ? undefined : evaluate(b, values);
  return {
    Equal: () => u === v,
    Negate: () => -u,
    Power: () => u ** v,
    Add: () => u + v,
    Subtract: () => u - v,
    Multiply: () => u * v,
    Divide: () => u / v,
    Sin: () => Math.sin(u),
    Cos: () => Math.cos(u),
    Tan: () => Math.tan(u),
    Cot: () => 1 / Math.tan(u),
    Csc: () => 1 / Math.sin(u),
    Sec: () => 1 / Math.cos(u),
    Ln: () => Math.log(u),
    Exp: () => Math.exp(u),
    Cosh: () => Math.cosh(u),
    Sinh: () => Math.sinh(u),
    Arctan: () => Math.atan(u),
  }[h]();
}
test("a half-angle chart covers every original component, including the stationary case", async () => {
  for (const name of ["Sin", "Cos"])
    for (const sign of [-1, 1]) {
      const angle = op("Add", "a", op("Multiply", "b", "x")),
        wave = [name, angle];
      const input = op(
        "Divide",
        op("Power", ["Tan", angle], 4),
        op("Add", "p", op("Multiply", op("Multiply", sign, "p"), wave)),
      );
      const p = rationalWave(input, ["a", "b", "p"]),
        candidate = p.value();
      assert.equal(p.assess(candidate).status, "proven");
      assert.equal(p.assess(op("Add", candidate, "x")).status, "unchecked");
      for (const b of [0, 1.3, -1.3])
        for (const x of [-3.1, -0.3, 1.8, 3.8]) {
          const v = { a: 0.3, b, p: 1.75, x },
            dx = 1e-6;
          const expected = evaluate(input, v);
          if (Math.abs(expected) > 1e5) continue;
          const derivative =
            (evaluate(candidate, { ...v, x: x + dx }) -
              evaluate(candidate, { ...v, x: x - dx })) /
            (2 * dx);
          assert.ok(
            Math.abs(derivative - expected) < 1e-5 * (1 + Math.abs(expected)),
          );
        }
      const result = await integrate(input, { parameters: ["a", "b", "p"] });
      assert.equal(
        result.trace.steps[0].proposal.request.relation.kind,
        "derivative_equals_input",
      );
      assert.ok(result.trace.steps[0].assessment.used.length > 0);
    }
});
test("no artificial pole at an admitted half-angle seam; no implicit generic parameter", () => {
  const c = ["Cos", "x"];
  for (const d of [op("Add", 2, c), op("Add", "a", c)])
    assert.equal(rationalWave(op("Divide", 1, d), ["a"]), undefined);
  assert.equal(
    rationalWave(
      op("Divide", 1, op("Add", 1, ["Cos", op("Power", "x", 2)])),
      [],
    ),
    undefined,
  );
  assert.equal(
    rationalWave(op("Divide", "undeclared", op("Add", 1, c)), []),
    undefined,
  );
});

test("exponential charts cover the entire real line for a positive hyperbolic denominator", () => {
  const f = op("Divide", 1, op("Add", 1, ["Cosh", "x"])),
    q = rationalWave(f, []),
    F = q.value();
  assert.equal(q.assess(F).status, "proven");
  for (const x of [-4, 0, 4]) {
    const h = 1e-5,
      d = (evaluate(F, { x: x + h }) - evaluate(F, { x: x - h })) / (2 * h);
    assert.ok(Math.abs(d - evaluate(f, { x })) < 1e-8);
  }
  assert.equal(
    q.assess(op("Add", 1, op("Multiply", 2, F))).status,
    "unchecked",
  );
  assert.equal(
    rationalWave(op("Divide", ["Sinh", "x"], ["Cos", "x"]), []),
    undefined,
  );
});
