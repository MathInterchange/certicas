import test from "node:test";
import assert from "node:assert/strict";
import { tangentMoments } from "./tangent-moments.ts";
import { integrate } from "./integrate.ts";
test("pole-pair moments bind the submitted value, coordinate and Laurent input", async () => {
  for (const name of ["Tan", "Cot"]) {
    const t = [name, ["Add", "h", ["Multiply", "s", "x"]]],
      base = ["Add", "a", ["Multiply", "b", t]];
    const p = ["Add", "A", ["Power", t, 2]],
      f = ["Multiply", ["Power", base, "m"], p];
    const params = ["a", "b", "m", "A", "s", "h"];
    const plan = tangentMoments(f, params),
      value = plan.value();
    assert.equal(plan.assess(value).status, "proven");
    assert.equal(plan.assess(["Negate", value]).status, "unchecked");
    assert.equal(
      plan.assess(value).artifact.orientation,
      name === "Tan" ? 1 : -1,
    );
    const res = await integrate(f, { parameters: params });
    assert.equal(res.trace.summary.status, "valid");
    assert.equal(
      res.trace.steps[0].proposal.request.relation.kind,
      "derivative_equals_input",
    );
  }
  assert.equal(
    tangentMoments(["Power", ["Tan", ["Ln", "x"]], "m"], ["m"]),
    undefined,
  );
});
