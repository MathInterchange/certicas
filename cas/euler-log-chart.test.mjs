import test from "node:test";
import assert from "node:assert/strict";
import { eulerLogChart } from "./euler-log-chart.ts";
test("principal log of a scaled power retains its winding and original poles", () => {
  const x = "x",
    arg = ["Divide", ["Add", 1, x], ["Add", 2, x]],
    input = ["Ln", ["Multiply", "c", ["Power", arg, "n"]]];
  const s = eulerLogChart(input, ["c", "n"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(["Ln", x]).status, "unchecked");
  const guards = s.premises.map((p) => JSON.parse(p.expression.source.text));
  assert.ok(guards.some((g) => g[0] === "Less" && g[2] === "Pi"));
  assert.ok(guards.some((g) => g[0] === "NotEqual"));
  assert.ok(!JSON.stringify(s.value()).includes("eulerChartConstant"));
});
