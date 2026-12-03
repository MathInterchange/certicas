import test from "node:test";
import assert from "node:assert/strict";
import { inverseWaveSubstitution } from "./inverse-wave-substitution.ts";
import { integrate } from "./integrate.ts";
test("principal inverse substitutions bind the slope, real domain and transformed power", async () => {
  for (const name of ["Arcsin", "Arccos", "Arcsinh", "Arccosh"]) {
    const inv = [name, ["Multiply", "c", "x"]],
      w = ["Power", ["Add", "a", ["Multiply", "b", inv]], "n"];
    const problem = inverseWaveSubstitution(w, ["a", "b", "c", "n"]);
    assert.equal(problem.assess(problem.value()).status, "proven");
    assert.equal(
      problem.assess(["Negate", problem.value()]).status,
      "unchecked",
    );
    const result = await integrate(w, { parameters: ["a", "b", "c", "n"] });
    assert.equal(result.trace.summary.status, "valid");
    assert.equal(problem.premises.length, Number(name !== "Arcsinh"));
    assert.deepEqual(problem.value().slice(0, 2), ["Which", ["Equal", "c", 0]]);
  }
  const inv = ["Arcsin", ["Multiply", "a", "x"]];
  assert.equal(
    inverseWaveSubstitution(
      ["Multiply", "x", ["Power", inv, "m"], "x"],
      ["a", "m"],
    ),
    undefined,
  );
  const p = inverseWaveSubstitution(
    ["Divide", ["Power", "x", 6], ["Power", inv, ["Divide", 3, 2]]],
    ["a"],
  );
  assert.deepEqual(p.assess(p.value()).used, [
    "inverse-real-domain",
    "inverse-weight-nonzero",
  ]);
  assert.equal(
    inverseWaveSubstitution(
      ["Multiply", "x", ["Power", ["Arcsin", ["Add", 1, "x"]], "m"]],
      ["m"],
    ),
    undefined,
  );
});
