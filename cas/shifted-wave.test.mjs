import { test } from "node:test";
import assert from "node:assert/strict";
import { shiftedWave } from "./shifted-wave.ts";
import { printCandidate } from "../benchmarks/reference.mjs";
import { integrate } from "./integrate.ts";
const op = (name, a, b) => [name, a, b],
  base = op("Add", "d", op("Multiply", "e", "x")),
  phase = op(
    "Add",
    op("Add", "a", op("Multiply", "b", "x")),
    op("Multiply", "c", op("Power", "x", 2)),
  ),
  parameters = ["a", "b", "c", "d", "e", "m"];
test("the translated quadratic identity and both slope cases are bound to the input", async () => {
  for (const name of ["Sin", "Cos", "Sinh", "Cosh"]) {
    const f = op("Multiply", op("Power", base, "m"), [name, phase]),
      p = shiftedWave(f, parameters),
      v = p.value();
    assert.equal(p.assess(v).status, "proven");
    assert.equal(p.assess(v[4]).status, "unchecked");
    const broken = structuredClone(v);
    broken[4][2] = 1;
    assert.equal(p.assess(broken).status, "unchecked");
    assert.ok(printCandidate(v, parameters)?.includes("Binomial("));
    const r = await integrate(f, { parameters });
    assert.equal(
      r.trace.steps[0].proposal.request.relation.kind,
      "derivative_equals_input",
    );
    assert.deepEqual(r.trace.summary.used, []);
  }
  assert.equal(
    shiftedWave(
      op("Multiply", op("Power", base, "x"), ["Sin", phase]),
      parameters,
    ),
    undefined,
  );
});
test("the component anchor and the Euler moment parameters bind the improved proposal", () => {
  const f = op("Multiply", op("Power", base, "m"), ["Cos", phase]);
  const plan = shiftedWave(f, parameters, true),
    old = shiftedWave(f, parameters);
  assert.equal(plan.assess(old.value()).status, "proven");
  const changed = JSON.parse(
    JSON.stringify(plan.value()).replace(
      '"Hypergeometric2F1",2',
      '"Hypergeometric2F1",3',
    ),
  );
  assert.equal(plan.assess(changed).status, "unchecked");
});
