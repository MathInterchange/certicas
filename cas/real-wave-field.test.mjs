import test from "node:test";
import assert from "node:assert/strict";
import { realWaveField } from "./real-wave-field.ts";
import { integrate } from "./integrate.ts";
import { printCandidate } from "../benchmarks/reference.mjs";
const sn = ["Sin", "x"],
  cs = ["Cos", "x"];
function numeric(f, x) {
  if (f === "Pi") return Math.PI;
  if (f === "x") return x;
  if (typeof f === "number") return f;
  if (f[0] === "Which") return numeric(f[numeric(f[1], x) ? 2 : 4], x);
  const ops = {
    Equal: (a, b) => a === b,
    Greater: (a, b) => a > b,
    Abs: Math.abs,
    Power: (a, b) => a ** b,
    Negate: (a) => -a,
    Add: (a, b) => a + b,
    Subtract: (a, b) => a - b,
    Multiply: (a, b) => a * b,
    Divide: (a, b) => a / b,
    Ln: Math.log,
    Sqrt: Math.sqrt,
    Arctan: Math.atan,
    Cos: Math.cos,
    Sin: Math.sin,
  };
  return ops[f[0]](...f.slice(1).map((a) => numeric(a, x)));
}
test("a nonzero period survives the two chart joins through several revolutions", () => {
  const f = ["Divide", 1, ["Add", 2, cs]],
    p = realWaveField(f, []),
    v = p.value(),
    h = 1e-5;
  assert.equal(p.assess(v).status, "proven");
  for (const x of [
    -3 * Math.PI,
    -Math.PI / 2,
    Math.PI / 2,
    Math.PI,
    (5 * Math.PI) / 2,
  ]) {
    assert.ok(
      Math.abs(
        (numeric(v, x + h) - numeric(v, x - h)) / (2 * h) - numeric(f, x),
      ) < 1e-7,
    );
  }
  assert.ok(
    Math.abs(
      numeric(v, 2 * Math.PI) - numeric(v, 0) - (2 * Math.PI) / Math.sqrt(3),
    ) < 1e-10,
  );
  v[2] = 0;
  assert.equal(p.assess(v).status, "unchecked");
});
test("preserve original poles, harmonic identities, and stationary frequency", async () => {
  const input = [
    "Divide",
    1,
    ["Power", ["Add", cs, ["Cos", ["Multiply", 3, "x"]]], 5],
  ];
  const result = await integrate(input);
  assert.equal(result.trace.summary.status, "valid");
  assert.ok(result.trace.context.premises.length);
  const E = ["Exp", ["Multiply", "m", "x"]],
    p = realWaveField(
      ["Divide", 1, ["Add", ["Divide", -5, E], ["Multiply", 2, E]]],
      ["m"],
    );
  assert.deepEqual(p.value()[1], ["Equal", "m", 0]);
  assert.equal(p.premises.length, 1);
  assert.equal(
    realWaveField(["Add", sn, ["Cos", ["Multiply", "a", "x"]]], ["a"]),
    undefined,
  );
  assert.ok(
    realWaveField(["Divide", ["Sinh", "x"], ["Add", 2, ["Cosh", "x"]]], []),
  );
  assert.equal(
    realWaveField(["Divide", sn, ["Add", "a", cs]], ["a"]),
    undefined,
  );
  assert.equal(
    printCandidate(["AlgebraicLogSum", ["List", 1, 0, 1], ["List", 1], sn]),
    "AlgebraicLogSum(sin(x),2,1,0,1,1)",
  );
});
test("descend the multiple-angle differential to sine and bind the archived atlas separately", () => {
  const f = [
    "Divide",
    1,
    ["Power", ["Add", cs, ["Cos", ["Multiply", 3, "x"]]], 5],
  ];
  const plan = realWaveField(f, []),
    previous = realWaveField(f, [], true);
  assert.ok(plan.assess(plan.value()).artifact.charts.sine);
  assert.ok(plan.assess(previous.value()).artifact.charts.south);
  for (const x of [0.21, 0.43, 2.4]) {
    const h = 1e-6,
      f0 = numeric(f, x),
      d =
        (numeric(plan.value(), x + h) - numeric(plan.value(), x - h)) / (2 * h);
    assert.ok(Math.abs(d - f0) < 1e-6 * (1 + Math.abs(f0)));
  }
});
