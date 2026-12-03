import test from "node:test";
import assert from "node:assert/strict";
import { binomialGauss } from "./binomial-gauss.ts";
import { integrate } from "./integrate.ts";
test("Chebyshev classifies each nondegenerate binomial differential with exact rational indices", async () => {
  const x4 = ["Power", "x", 4],
    Q = ["Add", "a", ["Multiply", "b", x4]],
    f = ["Divide", 1, ["Sqrt", Q]];
  for (const [w, elementary] of [
    [1, false],
    ["x", true],
    [["Power", "x", 3], true],
  ]) {
    const input = ["Multiply", w, ["Power", Q, ["Divide", -1, 2]]];
    const p = binomialGauss(input, ["a", "b"]),
      F = p.value(),
      proof = p.assess(F);
    assert.equal(proof.status, "proven");
    assert.equal(proof.artifact.moments[0].elementary, elementary);
    assert.equal(p.assess(["Negate", F]).status, "unchecked");
  }
  const checked = await integrate(f, { parameters: ["a", "b"] });
  assert.equal(checked.trace.summary.status, "valid");
  const folded = binomialGauss(
    [
      "Divide",
      1,
      [
        "Multiply",
        ["Sqrt", ["Subtract", 2, ["Multiply", 2, ["Power", "x", 2]]]],
        ["Sqrt", ["Add", 1, ["Power", "x", 2]]],
      ],
    ],
    [],
  );
  assert.equal(folded.premises.length, 2);
  assert.equal(
    folded.assess(folded.value()).artifact.moments[0].elementary,
    false,
  );
});
