import test from "node:test";
import assert from "node:assert/strict";
import { algebraicWaveChart } from "./algebraic-wave-chart.ts";
test("quadratic and reciprocal phases bind the Jacobian and its sheet", () => {
  for (const f of [
    ["Multiply", ["Add", 1, "x"], ["Tan", ["Add", "x", ["Power", "x", 2]]]],
    ["Multiply", ["Power", "x", 2], ["Sinh", ["Divide", 1, ["Power", "x", 2]]]],
  ]) {
    const s = algebraicWaveChart(f, []);
    assert.equal(s.assess(s.value()).status, "proven");
    assert.equal(s.assess(f).status, "unchecked");
    assert.ok(
      s.premises.some((p) => p.expression.source.text.includes('"Re"')),
    );
  }
  const mixed = [
    "Multiply",
    "x",
    ["Sin", ["Add", ["Power", "x", 2], ["Power", "x", 3]]],
  ];
  assert.equal(algebraicWaveChart(mixed, []), undefined);
});
