import test from "node:test";
import assert from "node:assert/strict";
import { suitePrimitives } from "../benchmarks/coverage-inputs.mjs";
import { quarticLogarithm } from "./quartic-logarithm.ts";
test("a quartic logarithm has constant norm and exact rational and radical derivatives", () => {
  const f = suitePrimitives.find((v) => v.id === "E2").source,
    s = quarticLogarithm(f);
  const F = s.value(),
    cert = s.assess(["Add", 8, F]);
  assert.equal(cert.status, "proven");
  assert.equal(cert.artifact.scale, "1/8");
  const changed = structuredClone(F);
  changed[1][1][1][1] = ["Add", changed[1][1][1][1], 1];
  assert.equal(s.assess(changed).status, "unchecked");
  assert.equal(s.assess(["Divide", F[1], 7]).status, "unchecked");
  const other = quarticLogarithm([
    "Divide",
    "x",
    ["Sqrt", ["Add", ["Power", "x", 4], 1]],
  ]);
  assert.equal(other.assess(other.value()).status, "proven");
});
