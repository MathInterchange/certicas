import test from "node:test";
import assert from "node:assert/strict";
import { integrate, primitiveResult } from "./integrate.ts";

test("the pulled-back series binds the original inverse angle, slope and domain", async () => {
  for (const head of [
    "Arctan",
    "Arctanh",
    "Arcsin",
    "Arccos",
    "Arcsinh",
    "Arccosh",
  ]) {
    const inverse = [head, ["Multiply", "c", "x"]];
    const f = [
      "Multiply",
      ["Power", "x", "m"],
      ["Power", ["Add", "a", inverse], "n"],
    ];
    const context = { parameters: ["a", "c", "m", "n"] };
    const { value, trace } = await integrate(f, context);
    assert.deepEqual(value[2], inverse);
    assert.equal(value[1][1][0], "TaylorTransport");
    assert.equal(trace.steps[0].assessment.status, "proven");
    assert.deepEqual(trace.steps[0].assessment.used, [
      "principal-inverse-chart",
      "inverse-image-of-wave-chart",
    ]);
    const changed = structuredClone(value);
    changed[2] = ["Negate", inverse];
    assert.equal(
      (
        await primitiveResult(
          f,
          changed,
          changed,
          trace.context.received[0],
          context,
        )
      ).trace.steps[0].assessment.status,
      "unchecked",
    );
  }
});

test("even acosh powers have checked circular and hyperbolic charts", async () => {
  const u = ["Multiply", "a", "x"];
  const f = [
    "Divide",
    ["Power", ["Arccosh", u], 2],
    ["Power", ["Subtract", "c", ["Multiply", "c", ["Power", u, 2]]], 2],
  ];
  const context = { parameters: ["a", "c"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(value[0], "Which");
  assert.deepEqual(value[2][2], ["Arccos", u]);
  assert.deepEqual(value[4][2], ["Arccosh", u]);
  assert.equal(trace.steps[0].assessment.status, "proven");
  const wrong = structuredClone(value);
  wrong[2] = value[4];
  assert.equal(
    (await primitiveResult(f, wrong, wrong, trace.context.received[0], context))
      .trace.steps[0].assessment.status,
    "unchecked",
  );
  const odd = structuredClone(f);
  odd[1][2] = 3;
  const ordinary = await integrate(odd, context);
  assert.equal(ordinary.value[0], "Apply");
});

test("secant and cosecant inverse charts use the reciprocal argument's principal cut", async () => {
  const { reciprocalInverseWave } = await import("./inverse-wave-transport.ts");
  for (const head of [
    "Arcsec",
    "Arccsc",
    "Arcsech",
    "Arccsch",
    "Arccot",
    "Arccoth",
  ]) {
    const v = [head, ["Multiply", "c", "x"]],
      f = ["Divide", "x", ["Power", ["Add", "a", v], 2]];
    const p = reciprocalInverseWave(f, ["a", "c"]);
    assert.ok(p);
    assert.deepEqual(p.value()[2], v);
    assert.ok(p.premises[0].expression.source.text.includes('"Divide",1'));
    assert.equal(p.assess(p.value()).status, "proven");
  }
});
