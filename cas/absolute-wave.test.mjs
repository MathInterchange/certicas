import test from "node:test";
import assert from "node:assert/strict";
import { absoluteWave } from "./absolute-wave.ts";
import { integrate } from "./integrate.ts";
const power = (a, n) => ["Power", a, n];
test("odd absolute powers retain their signs on both sides of trigonometric poles", async () => {
  for (const [head, p] of [
    ["Sec", 1],
    ["Csc", 3],
    ["Csch", 5],
    ["Coth", 1],
  ]) {
    const wave = [head, "x"],
      input = power(power(wave, 2), ["Divide", p, 2]);
    const problem = absoluteWave(input, []),
      value = problem.value();
    assert.equal(problem.assess(value).status, "proven");
    assert.deepEqual(value[1], [
      "Divide",
      input,
      p === 1 ? wave : power(wave, p),
    ]);
    assert.equal(problem.assess(value[2]).status, "unchecked");
    assert.equal((await integrate(input)).trace.summary.status, "valid");
  }
  assert.equal(absoluteWave(["Sqrt", power(["Sin", "x"], 2)], []), undefined);
});
test("an even exponent admits wave zeros and a vanishing or negative scale", () => {
  const wave = ["Tan", "x"],
    base = ["Multiply", "b", power(wave, 4)],
    input = ["Sqrt", base];
  const p = absoluteWave(input, ["b"]),
    value = p.value();
  assert.equal(p.assess(value).status, "proven");
  const scale = [
    "Which",
    ["Greater", "b", 0],
    power("b", ["Divide", 1, 2]),
    "True",
    0,
  ];
  assert.equal(p.assess(["Multiply", scale, value[2]]).status, "proven");
  assert.deepEqual(value[1][2], [
    "Which",
    ["Equal", wave, 0],
    scale[2],
    "True",
    ["Divide", input, power(wave, 2)],
  ]);
  assert.deepEqual(
    p.premises.map((p) => JSON.parse(p.expression.source.text)),
    [
      ["NotEqual", ["Cos", "x"], 0],
      ["GreaterEqual", base, 0],
    ],
  );
  assert.equal(
    absoluteWave(["Sqrt", ["Multiply", "x", power(wave, 4)]], []),
    undefined,
  );
  const oldHole = [
    "Divide",
    1,
    power(power(["Sin", "x"], 2), ["Divide", -1, 2]),
  ];
  assert.ok(
    absoluteWave(oldHole, []).premises.some(
      (p) => p.id === "original-wave-nonzero",
    ),
  );
});
