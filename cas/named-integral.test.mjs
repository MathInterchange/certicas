import test from "node:test";
import assert from "node:assert/strict";
import { namedIntegral } from "./named-integral.ts";
import { integrate } from "./integrate.ts";
test("named-function receipts retain the branch, logarithmic chain factor and stationary specialization", async () => {
  const z = ["Add", "a", ["Multiply", "b", "x"]];
  for (const h of [
    "SinIntegral",
    "CosIntegral",
    "SinhIntegral",
    "CoshIntegral",
    "ExpIntegralEi",
    "FresnelC",
    "FresnelS",
    "Erf",
    "Erfc",
    "Erfi",
  ]) {
    const f = [h, z],
      p = namedIntegral(f, ["a", "b"]);
    assert.equal(p.assess(p.value()).status, "proven");
    assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
    assert.deepEqual(p.value()[2], ["Multiply", "x", f]);
  }
  const f = [
    "Divide",
    ["FresnelC", ["Ln", ["Multiply", "c", ["Power", "x", "n"]]]],
    "x",
  ];
  const p = namedIntegral(f, ["c", "n"]);
  assert.deepEqual(p.assess(p.value()).used, [
    "positive-log-argument",
    "original-denominator",
  ]);
  assert.equal(
    (await integrate(f, { parameters: ["c", "n"] })).trace.summary.status,
    "valid",
  );
  assert.equal(
    namedIntegral(["UnknownSpecialFunction", z], ["a", "b"]),
    undefined,
  );
  assert.equal(
    namedIntegral(["Power", ["CosIntegral", z], 2], ["a", "b"]),
    undefined,
  );
});
