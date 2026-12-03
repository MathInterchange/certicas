import test from "node:test";
import assert from "node:assert/strict";
import { specializePoles } from "./pole-coefficients.ts";
import { rationalPolePrimitive } from "./laurent-poles.ts";
import { integrate, primitiveResult } from "./integrate.ts";

test("specialization recomputes multiplicities, improper quotient and coalescing residues exactly", () => {
  const simple = specializePoles([1], [1, 0, 1]);
  assert.deepEqual(simple.poles, [
    {
      multiplicity: 1,
      roots: ["1", "0", "1"],
      principalCoefficients: [["0", "-1/2"]],
    },
  ]);
  const repeated = specializePoles([2, -2, 1], [1, -2, 1]); // 1 + 1/(x-1)^2
  assert.deepEqual(repeated.poles, [
    {
      multiplicity: 2,
      roots: ["-1", "1"],
      principalCoefficients: [["0"], ["1"]],
    },
  ]);
  assert.deepEqual(repeated.regularPrimitive, ["0", "1"]);
  assert.deepEqual(specializePoles([1, 1], [1, 1, 0]).poles, []);
  assert.throws(() => specializePoles([1], [0]));
});
test("a pole certificate binds both coefficient lists and retains pre-cancellation holes", async () => {
  const x = "x",
    f = [
      "Multiply",
      ["Divide", x, x],
      ["Divide", 1, ["Power", ["Add", "a", ["Power", x, 3]], 3]],
    ];
  const p = rationalPolePrimitive(f, ["a"]);
  assert.ok(p);
  assert.ok(
    p.premises.some((v) => v.expression.source.text === '["NotEqual","x",0]'),
  );
  const { value, trace } = await integrate(f, { parameters: ["a"] });
  const bad = structuredClone(value);
  bad[1] = ["List", 0];
  assert.equal(trace.steps[0].assessment.status, "proven");
  assert.equal(
    (
      await primitiveResult(f, bad, bad, trace.context.received[0], {
        parameters: ["a"],
      })
    ).trace.steps[0].assessment.status,
    "unchecked",
  );
});

test("a completed quadratic admits its center and all three discriminant cases", async () => {
  const { constantQuadraticPole } =
    await import("./constant-quadratic-pole.ts");
  const den = ["Add", ["Power", "x", 2], ["Cos", "a"]];
  const job = constantQuadraticPole(["Divide", 1, den], ["a"]);
  assert.ok(job);
  assert.deepEqual(
    job.premises.map((p) => JSON.parse(p.expression.source.text)),
    [["NotEqual", den, 0]],
  );
  const verdict = job.assess(job.value());
  assert.equal(verdict.status, "proven");
  assert.ok(JSON.stringify(job.value()).includes('"Arctan"'));
  assert.ok(JSON.stringify(job.value()).includes('"Ln"'));
  assert.equal(job.assess(0).status, "unchecked");
});
