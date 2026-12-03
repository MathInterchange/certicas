import assert from "node:assert/strict";
import test from "node:test";
import { logPowerProduct } from "./log-power-product.ts";
import { integrate, primitiveResult } from "./integrate.ts";
const mul = (a, b) => ["Multiply", a, b],
  pow = (a, b) => ["Power", a, b];
const params = ["a", "b", "c", "g", "m", "n", "p"];
const U = ["Add", "a", mul("b", ["Ln", mul("c", pow("x", "n"))])];
const input = mul(pow(mul("g", "x"), "m"), pow(U, "p"));
const group = logPowerProduct(input, params),
  value = group.value();
const defaults = { a: 1, b: 1.2, c: 1.3, g: 0.9, m: 1.1, n: 0.7, p: 0.5 };
function evaluate(expr, env) {
  if (typeof expr === "number") return expr;
  if (typeof expr === "string") return env[expr];
  const [op, ...args] = expr;
  const val = (e) => evaluate(e, env);
  if (op === "Which") return val(val(args[0]) ? args[1] : args[3]);
  if (op === "Sum") {
    const [, v, lo, hi] = args[1];
    let total = 0;
    for (let i = val(lo); i <= val(hi); i++)
      total += evaluate(args[0], { ...env, [v]: i });
    return total;
  }
  const [a, b, z] = args.map(val);
  switch (op) {
    case "GreaterEqual":
      return a >= b;
    case "Equal":
      return a === b;
    case "Element":
      return Number.isInteger(a);
    case "Add":
      return a + b;
    case "Subtract":
      return a - b;
    case "Multiply":
      return a * b;
    case "Divide":
      return a / b;
    case "Power":
      if (a === 0 && b === 0 && env.indeterminateZero) throw Error("0^0");
      return a < 0 && b === 1 / 3 ? Math.cbrt(a) : a ** b;
    case "Exp":
      return Math.exp(a);
    case "Ln":
      return Math.log(a);
    case "Abs":
      return Math.abs(a);
    case "Negate":
      return -a;
    case "Factorial": {
      let f = 1;
      for (let j = 2; j <= a; j++) f *= j;
      return f;
    }
    case "Hypergeometric1F1": {
      let sum = 1,
        t = 1;
      for (let j = 1; j < 128; j++) {
        t *= (z * (a + j - 1)) / (j * (b + j - 1));
        sum += t;
      }
      return sum;
    }
    case "ExpIntegralEi": {
      if (a < -4) {
        const h = 1 / 32,
          integrand = (t) => Math.exp(-t) / (t - a);
        let sum = integrand(0) + integrand(40);
        for (let j = 1; j < 1280; j++)
          sum += (j % 2 ? 4 : 2) * integrand(h * j);
        return (-Math.exp(a) * h * sum) / 3;
      }
      let sum = 0.5772156649015329 + Math.log(Math.abs(a)),
        t = 1;
      for (let j = 1; j < 100; j++) {
        t *= a / j;
        sum += t / j;
      }
      return sum;
    }
    default:
      throw Error(op);
  }
}
test("positive and integer branches give the derivative of the unspecialized input", () => {
  for (const args of [
    { p: 2.5 },
    { p: -2.5 },
    { p: 0 },
    { p: 4 },
    { p: -1 },
    { p: -3 },
    { p: -3, a: -6 },
    { m: -1, p: 0.5 },
    { m: -1, p: -1, a: -6 },
    { n: 0 },
    { b: 0, m: -1, p: -2 },
  ]) {
    const env = { ...defaults, ...args };
    const x = 0.9,
      h = 1e-5,
      at = (v, f) => evaluate(f, { ...env, x: v });
    const diff = (at(x + h, value) - at(x - h, value)) / (2 * h);
    assert.ok(
      Math.abs(diff - at(x, input)) < 2e-7 * (1 + Math.abs(diff)),
      JSON.stringify(args),
    );
  }
});
test("the public trace carries only the original domain and the checked subclaims", async () => {
  const base = { parameters: params };
  const raw = await integrate(input, base);
  assert.equal(raw.trace.steps[0].assessment.status, "proven");
  assert.deepEqual(raw.trace.summary.used, ["log-positive"]);
  assert.deepEqual(raw.trace.context.received[0].premises, []);
  assert.deepEqual(
    raw.trace.steps[0].assessment.evidence.artifact.raisedPower,
    mul(U, pow(U, "p")),
  );
  const positive = await integrate(input, {
    ...base,
    positiveBases: ["x", "c", "g", U, U],
  });
  assert.deepEqual(positive.trace.context.received[0].premises, [
    "positive-x",
    "positive-log-scale",
    "positive-weight-scale",
    "positive-log-power-base",
  ]);
  assert.deepEqual(positive.trace.summary.used, ["log-positive"]);
  assert.equal(positive.trace.steps[0].assessment.status, "proven");
  const negative = await integrate(input, {
    parameters: params.filter((s) => s !== "p"),
    positiveBases: ["x", "c", "g", ["Negate", U]],
    integerParameters: ["p"],
  });
  assert.equal(negative.trace.steps[0].assessment.status, "proven");
  assert.equal(
    negative.trace.context.variables.find((v) => v.name === "p").membership
      .arguments[1].name,
    "Z",
  );
  const altered = structuredClone(value);
  altered[4][4][4][2][1] = 2;
  const assessed = await primitiveResult(
    input,
    altered,
    altered,
    { id: "student", engine: "student", representation: "MathJSON" },
    { ...base, positiveBases: ["x", "c", "g", U] },
  );
  assert.deepEqual(
    assessed.trace.steps[0].assessment.remaining.map((o) => o.id),
    ["kummer_derivative"],
  );
  for (const [branch, modify] of [
    [
      "integration_by_parts_coefficients",
      (v) => {
        v[4][4][2][2][2][2][3] = 1;
      },
    ],
    [
      "negative_integer_ei_recurrence",
      (v) => {
        v[4][4][2][4][2][2][2][2] = 2;
      },
    ],
  ]) {
    const wrong = structuredClone(value);
    modify(wrong);
    assert.deepEqual(group.assess(wrong, [], []).open, [branch]);
  }
});

test("negative odd-root branches, U=0, and x=0 use the original powers", () => {
  for (const point of [
    { x: -8, m: 1 / 3, n: 1 / 3, c: -1, a: -3, p: 1 / 3 },
    { x: -8, m: -1, n: 1 / 3, c: -1, a: -3, p: 1 / 3 },
    { x: -8, g: 0, m: 1 / 3, n: 1 / 3, c: -1, a: -3, p: 1 / 3 },
    { x: 1, g: 1, c: 1, a: 0, p: 3, indeterminateZero: true },
    { x: 0, n: 0, m: 0, c: 1, p: 1 / 3 },
  ]) {
    const env = { ...defaults, ...point },
      h = 1e-4;
    const at = (x, e) => evaluate(e, { ...env, x });
    const diff = (at(point.x + h, value) - at(point.x - h, value)) / (2 * h);
    assert.ok(Math.abs(at(point.x, value)) < Infinity);
    assert.ok(
      Math.abs(diff - at(point.x, input)) < 1e-7,
      JSON.stringify({ point, diff, exact: at(point.x, input) }),
    );
  }
  for (const m of [-1, 0.7]) {
    const env = { ...defaults, g: 1, b: 1, n: 1, a: 0, c: 1, m, p: 1 / 3 };
    const center = evaluate(value, { ...env, x: 1 });
    for (const delta of [-1e-12, 1e-12]) {
      const quotient =
        (evaluate(value, { ...env, x: 1 + delta }) - center) / delta;
      assert.ok(Math.abs(quotient) < 1e-4);
    }
  }
});

test("logarithmic moments bind unit, reciprocal and nested weights and their pole", async () => {
  const log = ["Ln", mul("c", pow("x", "n"))];
  for (const f of [
    pow(U, "p"),
    ["Divide", pow(U, 2), pow("x", 2)],
    mul(pow(mul("g", pow("x", "n")), "m"), pow(U, "p")),
    ["Divide", pow(mul("g", "x"), ["Add", -1, "n"]), log],
  ]) {
    const { value, trace } = await integrate(f, { parameters: params });
    assert.equal(trace.steps[0].assessment.status, "proven");
    assert.ok(
      trace.context.premises.some((p) => p.id === "regular-coordinate"),
    );
    const altered = structuredClone(value);
    altered[4] = 0;
    const replay = await primitiveResult(
      f,
      altered,
      altered,
      trace.context.received[0],
      { parameters: params },
    );
    assert.equal(replay.trace.steps[0].assessment.status, "unchecked");
  }
});
