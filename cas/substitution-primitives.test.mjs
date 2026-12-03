import test from "node:test";
import assert from "node:assert/strict";
import { suitePrimitives } from "../benchmarks/coverage-inputs.mjs";
import { substitutionPrimitive } from "./substitution-primitives.ts";
import { integrate, primitiveResult } from "./integrate.ts";
for (const id of ["E1", "E3", "E5", "E6", "E9"])
  test(
    id +
      " checks the derivative of the submitted primitive on its natural real domain",
    async () => {
      const input = suitePrimitives.find((v) => v.id === id).source;
      const s = await integrate(input);
      assert.equal(s.trace.steps[0].assessment.status, "proven");
      const receipt = s.trace.context.received[0];
      for (const [v, expected] of [
        [["Add", 7, s.value], "proven"],
        [["Multiply", 2, s.value], "unchecked"],
        [["Divide", s.value, ["Subtract", "x", "x"]], "unchecked"],
      ]) {
        assert.equal(
          (await primitiveResult(input, v, v, receipt)).trace.steps[0]
            .assessment.status,
          expected,
        );
      }
      const weighted = await integrate(["Multiply", 3, input]);
      assert.equal(weighted.trace.summary.status, "valid");
    },
  );

test("logarithmic and radical charts preserve branches and independently check the derivative", () => {
  const x = "x",
    log = ["Ln", x],
    mul = (a, b) => ["Multiply", a, b];
  const p = substitutionPrimitive(mul(["Power", x, 7], log));
  assert.deepEqual(p.assess(p.value()).used, ["log-positive"]);
  assert.equal(p.assess(mul(2, p.value())).status, "unchecked");
  const iter = substitutionPrimitive(["Divide", 1, mul(x, log)]);
  assert.deepEqual(iter.assess(iter.value()).used, [
    "log-positive",
    "log-nonzero",
  ]);
  assert.equal(iter.assess(["Ln", log]).status, "unchecked");
  for (const c of [1, 3, 9]) {
    const h = ["Sqrt", ["Add", c, ["Power", x, 2]]];
    for (const f of [h, ["Divide", 1, h]]) {
      const q = substitutionPrimitive(f);
      assert.equal(q.assess(q.value()).status, "proven");
      assert.equal(q.assess(["Add", q.value(), x]).status, "unchecked");
    }
  }
  assert.equal(
    substitutionPrimitive(["Sqrt", ["Add", ["Power", "x", 2], -4]]),
    undefined,
  );
});

test("square-root substitution yields a finite elementary primitive including its endpoint", async () => {
  for (const name of ["Sin", "Cos", "Sinh", "Cosh"]) {
    const f = [name, ["Sqrt", "x"]],
      result = await integrate(f);
    assert.equal(result.trace.summary.status, "valid");
    assert.ok(!JSON.stringify(result.value).includes('"Sum"'));
    const p = substitutionPrimitive(f);
    assert.equal(p.assess(["Multiply", -1, result.value]).status, "unchecked");
  }
});
