import test from "node:test";
import assert from "node:assert/strict";
import { unsupportedClasses } from "./integration-priorities.mjs";
test("workload classes distinguish exact rational exponents and variable-dependent waves", () => {
  const input = [
    ["Power", "x", ["Multiply", 3, ["Power", 2, -1]]],
    ["Power", "x", ["Divide", 6, 2]],
    ["Power", "x", "m"],
    ["Power", "x", "x"],
    ["Multiply", ["Cos", "a"], ["Sqrt", "x"]],
    ["Multiply", ["Cos", "x"], ["Ln", "x"]],
  ];
  const rows = input.map((f, i) => ({
    family: "F",
    mode: "kernel",
    index: i + 1,
    input: f,
    outcome: "unsupported",
  }));
  const groups = Object.fromEntries(
    unsupportedClasses(rows).map((g) => [g.group, g.ids]),
  );
  assert.deepEqual(groups["Algebraic radicals"], ["F1", "F5"]);
  assert.deepEqual(groups["Rational or polynomial"], ["F2"]);
  assert.deepEqual(groups["Parameter powers"], ["F3"]);
  assert.deepEqual(groups["Variable exponent"], ["F4"]);
  assert.deepEqual(groups["Circular trigonometric"], ["F6"]);
});

test("circular shapes count overlapping features once and exclude occurrences in coefficients", async () => {
  const { circularShapes } = await import("./integration-priorities.mjs");
  const inputs = [
    ["Multiply", "x", ["Power", ["Tan", ["Power", "x", 2]], "m"]],
    ["Divide", 1, ["Add", "a", ["Sin", "x"]]],
    ["Multiply", ["Cos", "a"], "x"],
  ];
  const rows = inputs.map((input, i) => ({
    family: "F",
    mode: "kernel",
    index: i + 1,
    input,
    outcome: "unsupported",
  }));
  const groups = Object.fromEntries(
    circularShapes(rows).map((g) => [g.group, g.ids]),
  );
  assert.deepEqual(groups["Polynomial factor outside the wave"], ["F1"]);
  assert.deepEqual(groups["General power involving tan, cot, sec or csc"], [
    "F1",
  ]);
  assert.deepEqual(groups["Non-affine circular argument"], ["F1"]);
  assert.deepEqual(groups["Rational in one affine circular angle"], ["F2"]);
});
