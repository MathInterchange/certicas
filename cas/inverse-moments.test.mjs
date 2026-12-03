import { test } from "node:test";
import assert from "node:assert/strict";
import { inverseMoments } from "./inverse-moments.ts";
import { integrate } from "./integrate.ts";
const op = (name, a, b) => [name, a, b];
function evaluate(f, vars) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return vars[f];
  const [op, a, b] = f,
    u = evaluate(a, vars);
  if (op === "Which") return evaluate(u ? b : f[4], vars);
  const v = b === undefined ? undefined : evaluate(b, vars);
  return {
    Equal: () => u === v,
    Negate: () => -u,
    Power: () => u ** v,
    Add: () => u + v,
    Subtract: () => u - v,
    Multiply: () => u * v,
    Divide: () => u / v,
    Sqrt: () => Math.sqrt(u),
    Arcsin: () => Math.asin(u),
    Arccos: () => Math.acos(u),
    Arcsinh: () => Math.asinh(u),
    Arccosh: () => Math.acosh(u),
  }[op]();
}
test("polynomial inverse moments recover both slope branches and bind the real domain", async () => {
  for (const name of ["Arcsin", "Arccos", "Arcsinh", "Arccosh"]) {
    const arg = op("Add", "a", op("Multiply", "b", "x")),
      f = op("Multiply", op("Power", "x", 3), op("Power", [name, arg], 2));
    const problem = inverseMoments(f, ["a", "b"]),
      F = problem.value();
    assert.equal(problem.assess(F).status, "proven");
    assert.equal(problem.assess(op("Add", F, "x")).status, "unchecked");
    const result = await integrate(f, { parameters: ["a", "b"] });
    assert.equal(
      result.trace.steps[0].proposal.request.relation.kind,
      "derivative_equals_input",
    );
    assert.equal(problem.premises.length, Number(name !== "Arcsinh"));
    for (const b of [0, -1.2, 1.3]) {
      const x = 0.3,
        v = { a: name === "Arccosh" ? 2 : 0.04, b, x },
        h = 1e-5;
      const d =
        (evaluate(F, { ...v, x: x + h }) - evaluate(F, { ...v, x: x - h })) /
        (2 * h);
      assert.ok(Math.abs(d - evaluate(f, v)) < 1e-7);
    }
  }
});
test("a reciprocal radical excludes the endpoint and must match the argument identity", () => {
  const arc = ["Arccos", "x"],
    root = ["Sqrt", op("Subtract", 1, op("Power", "x", 2))];
  const q = inverseMoments(op("Divide", arc, root), []);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.match(q.premises[0].expression.source.text, /"Less",/);
  assert.equal(
    inverseMoments(op("Divide", arc, ["Sqrt", op("Add", 1, "x")]), []),
    undefined,
  );
  assert.equal(inverseMoments(op("Multiply", "inverseW", arc), []), undefined);
});
