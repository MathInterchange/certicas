import test from "node:test";
import assert from "node:assert/strict";
import { integrate, primitiveResult } from "./integrate.ts";
import { logarithmicParts } from "./logarithmic-parts.ts";
const log = (x) => ["Ln", x],
  mul = (a, b) => ["Multiply", a, b],
  div = (a, b) => ["Divide", a, b],
  add = (a, b) => ["Add", a, b],
  pow = (a, b) => ["Power", a, b];
function at(f, x, params = {}) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return f === "x" ? x : params[f];
  const [h, ...a] = f;
  const e = (i) => at(a[i], x, params);
  if (h === "Which") return e(0) ? e(1) : e(3);
  if (h === "Ln") return Math.log(e(0));
  if (h === "Subtract") return e(0) - e(1);
  if (h === "Add") return e(0) + e(1);
  if (h === "Divide") return e(0) / e(1);
  if (h === "Multiply") return e(0) * e(1);
  if (h === "Power") return e(0) ** e(1);
  if (h === "Equal") return e(0) === e(1);
  throw Error(h);
}
test("Hermite integration by parts retains a cancelled rational hole", () => {
  const f = div(log(add(1, pow("x", 2))), pow("x", 2));
  const study = logarithmicParts(f, []);
  assert.ok(study);
  assert.equal(study.assess(study.value()).status, "proven");
  assert.ok(
    study.premises.some(
      (p) => JSON.parse(p.expression.source.text)[0] === "NotEqual",
    ),
  );
  assert.equal(study.assess(0).status, "unchecked");
});
test("polynomial logarithmic powers include the stationary affine factor", async () => {
  const L = log(mul("c", pow(add("a", mul("b", "x")), "n")));
  const f = mul(pow("x", 2), pow(L, 3)),
    context = { parameters: ["a", "b", "c", "n"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(trace.steps[0].assessment.status, "proven");
  for (const b of [0, 0.7]) {
    const p = { a: 1.6, b, c: 1.2, n: 1.4 },
      x = 0.8,
      h = 1e-5;
    assert.ok(
      Math.abs(
        (at(value, x + h, p) - at(value, x - h, p)) / (2 * h) - at(f, x, p),
      ) < 1e-6,
    );
  }
  assert.equal(
    (await primitiveResult(f, 0, 0, trace.context.received[0], context)).trace
      .steps[0].assessment.status,
    "unchecked",
  );
});
test("a distinct simple pole yields a dilogarithm with a nonzero residue guard", async () => {
  const f = div(log(add("a", mul("b", "x"))), "x"),
    context = { parameters: ["a", "b"] };
  const { value, trace } = await integrate(f, context);
  assert.ok(JSON.stringify(value).includes('"PolyLog",2'));
  assert.ok(
    trace.context.premises.some(
      (p) => JSON.parse(p.expression.source.text)[0] === "NotEqual",
    ),
  );
  const a = trace.steps[0].assessment;
  assert.equal(a.status, "proven");
  assert.ok(
    a.evidence.artifact.reductions[0].nonElementary.includes("residue"),
  );
  assert.equal(
    (await primitiveResult(f, 1, 1, trace.context.received[0], context)).trace
      .steps[0].assessment.status,
    "unchecked",
  );
  // When both poles coincide, the higher logarithmic power is elementary.
  const samePole = await integrate(div(log("x"), "x"));
  assert.ok(!JSON.stringify(samePole.value).includes('"PolyLog"'));
});

test("a pole shared with one log factor uses the elementary half-square there", async () => {
  const x = "x",
    t = add(2, mul(3, x));
  const f = div(log(div(t, add(5, mul(7, x)))), t);
  const study = logarithmicParts(f, []);
  assert.ok(study);
  assert.equal(study.assess(study.value()).status, "proven");
  assert.doesNotMatch(JSON.stringify(study.value()), /\["Divide",[^\]]+,0\]/);
});
