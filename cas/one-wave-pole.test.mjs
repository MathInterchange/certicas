import test from "node:test";
import assert from "node:assert/strict";
import { oneWavePole } from "./one-wave-pole.ts";
import { affineTrigPole } from "./affine-trigonometric-pole.ts";
const op = (name, a, b) => [name, a, b],
  pow = (a, n) => op("Power", a, n);
function at(f, env) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return env[f];
  const [h, a, b] = f,
    u = at(a, env);
  if (h === "Which") return at(u ? b : f[4], env);
  const v = b === undefined ? undefined : at(b, env);
  return {
    Equal: () => u === v,
    Greater: () => u > v,
    Add: () => u + v,
    Subtract: () => u - v,
    Multiply: () => u * v,
    Divide: () => u / v,
    Power: () => u ** v,
    Negate: () => -u,
    Sin: () => Math.sin(u),
    Csc: () => 1 / Math.sin(u),
    Cos: () => Math.cos(u),
    Sec: () => 1 / Math.cos(u),
    Sqrt: () => Math.sqrt(u),
    Arctan: () => Math.atan(u),
    Ln: () => Math.log(u),
  }[h]();
}
test("higher-order symbolic pole primitives verify at repeated, positive and negative discriminants", () => {
  const phase = op("Add", "h", op("Multiply", "d", "x")),
    D = op("Add", "a", op("Multiply", "b", ["Cos", phase]));
  for (let k = 2; k <= 4; k++) {
    const f = op("Divide", op("Add", 1, ["Sin", phase]), pow(D, k)),
      p = affineTrigPole(f, ["a", "b", "h", "d"]);
    const F = p.value();
    assert.equal(p.assess(F).status, "proven");
    for (const [a, b] of [
      [2, 1],
      [-2, 1],
      [1, 1],
      [-1, 1],
      [0, 2],
      [2, 0],
    ])
      for (const d of [0, 1.3]) {
        const x = 0.7,
          env = { h: 0.8, a, b, d, x },
          dx = 1e-5,
          deriv =
            (at(F, { ...env, x: x + dx }) - at(F, { ...env, x: x - dx })) /
            (2 * dx);
        assert.ok(
          Math.abs(deriv - at(f, env)) < 3e-6 * (1 + Math.abs(at(f, env))),
          JSON.stringify([a, b, d, k]),
        );
      }
  }
});
test("partial fractions preserve a reciprocal wave's pole and both parameter drops", () => {
  for (const name of ["Cos", "Sec"]) {
    const den = op("Add", "a", op("Multiply", "b", [name, "x"])),
      f = op("Divide", pow(op("Add", 1, ["Sec", "x"]), 2), pow(den, 2));
    const p = oneWavePole(f, ["a", "b"]),
      F = p.value();
    assert.deepEqual(p.assess(F).used, ["cosine-nonzero", "source-pole"]);
    assert.equal(p.assess(op("Add", "x", F)).status, "unchecked");
    for (const x of [-3.1, -0.8, 0.4, 3.2])
      for (const [a, b] of [
        [3, 1],
        [0, 1],
        [2, 0],
        [1, -1],
        [1, 1],
      ]) {
        const env = { a, b, x },
          dx = 1e-6,
          expected = at(f, env);
        if (Math.abs(expected) > 1e4) continue;
        const deriv =
          (at(F, { ...env, x: x + dx }) - at(F, { ...env, x: x - dx })) /
          (2 * dx);
        assert.ok(Math.abs(deriv - expected) < 1e-5 * (1 + Math.abs(expected)));
      }
  }
});

test("a centered squared pole has one rational primitive on all source components", () => {
  const den = op(
    "Add",
    op("Multiply", "a", ["Cos", "x"]),
    op("Multiply", "b", ["Sin", "x"]),
  );
  const f = op("Divide", 1, pow(den, 2));
  const problem = affineTrigPole(f, ["a", "b"]),
    F = problem.value();
  assert.equal(problem.assess(F).status, "proven");
  assert.doesNotMatch(JSON.stringify(F), /Which|Arctan|Ln/);
  for (const [a, b, x] of [
    [1, 0, Math.PI],
    [0, -1, 0.4],
    [2, 2, -1],
    [-1, 3, 0.6],
  ]) {
    const h = 1e-6;
    const derivative =
      (at(F, { a, b, x: x + h }) - at(F, { a, b, x: x - h })) / (2 * h);
    assert.ok(Math.abs(derivative - at(f, { a, b, x })) < 1e-7);
  }
});
