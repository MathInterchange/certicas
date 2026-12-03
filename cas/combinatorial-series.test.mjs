import assert from "node:assert/strict";
import test from "node:test";
import { combinatorialSeries } from "./combinatorial-series.ts";
const n = "j",
  square = ["Power", n, 2],
  P = (f, s) => ({
    command: ["Product", f, ["Tuple", n, s, "PositiveInfinity"]],
  });
test("telescoping products retain the start index and avoid zero factors", () => {
  const f = ["Subtract", 1, ["Divide", 4, square]];
  const s = combinatorialSeries(P(f, 3));
  assert.deepEqual(s.value, ["Divide", 1, 6]);
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(combinatorialSeries(P(f, 2)), undefined);
  const d = ["Multiply", 4, square];
  const w = combinatorialSeries(P(["Divide", d, ["Subtract", d, 1]], 2));
  assert.equal(w.assess(["Divide", ["Multiply", 3, "Pi"], 8]).status, "proven");
});
test("Vandermonde requires nonnegative integral order", () => {
  const command = [
    "Sum",
    ["Power", ["Binomial", "m", "j"], 2],
    ["Tuple", "j", 0, "m"],
  ];
  const source = {
    command,
    domains: { m: "integer" },
    premises: [["Greater", "m", 0]],
  };
  const v = combinatorialSeries(source);
  assert.deepEqual(v.assess(["Binomial", ["Add", "m", "m"], "m"]).used, [
    "premise-1",
  ]);
  assert.equal(
    combinatorialSeries({ ...source, domains: { m: "real" } }),
    undefined,
  );
  assert.equal(combinatorialSeries({ ...source, premises: [] }), undefined);
});
