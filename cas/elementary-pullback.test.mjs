import test from "node:test";
import assert from "node:assert/strict";
import { elementaryPullback } from "./elementary-pullback.ts";
test("root and inverse exponential changes certify the pullback with its differential", () => {
  for (const f of [
    ["Arcsec", ["Sqrt", "x"]],
    ["Divide", ["Power", "x", 4], ["Exp", ["Arcsech", ["Multiply", "a", "x"]]]],
    [
      "Divide",
      ["Exp", ["Multiply", 2, ["Arccsch", ["Multiply", "a", "x"]]]],
      "x",
    ],
  ]) {
    const study = elementaryPullback(f, ["a"]);
    const proof = study.assess(study.value());
    assert.equal(proof.status, "proven");
    assert.ok(proof.artifact.jacobian);
    assert.equal(study.assess(["Negate", study.value()]).status, "unchecked");
  }
});

test("even multiples remove the inverse hyperbolic logarithm jump on the real axis", () => {
  for (const op of ["Arctanh", "Arccoth"]) {
    const input = ["Divide", 1, ["Exp", ["Multiply", 2, [op, "x"]]]];
    const study = elementaryPullback(input, []);
    const proof = study.assess(study.value());
    assert.equal(proof.status, "proven");
    assert.equal(proof.artifact.identities[0].original[1][2][0], op);
    for (const endpoint of [-1, 1])
      assert.ok(
        study.premises.some(
          (p) =>
            p.expression.source.text ===
            JSON.stringify(["NotEqual", "x", endpoint]),
        ),
      );
    assert.equal(study.assess(0).status, "unchecked");
  }
  const odd = elementaryPullback(
    ["Exp", ["Multiply", 3, ["Arccoth", "x"]]],
    [],
  );
  assert.equal(odd?.assess(odd.value()).artifact?.identities, undefined);
});
