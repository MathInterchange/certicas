import test from "node:test";
import assert from "node:assert/strict";
import { eulerProductMoment } from "./euler-product-moment.ts";
test("Lauricella factors retain orders, branch guards and the singular-weight base point", () => {
  const factors = [
    "Divide",
    ["Sqrt", ["Add", 2, ["Power", "x", 2]]],
    ["Power", ["Add", 1, ["Power", "x", 2]], 2],
  ];
  for (const f of [factors, ["Divide", factors, ["Power", "x", 4]]]) {
    const study = eulerProductMoment(f, []),
      proof = study.assess(study.value());
    assert.equal(proof.status, "proven");
    assert.ok(JSON.stringify(study.value()).includes("LauricellaFD"));
    assert.equal(study.assess(["Negate", study.value()]).status, "unchecked");
    if (f !== factors) assert.ok(JSON.stringify(study.premises).includes("Pi"));
  }
  assert.equal(
    eulerProductMoment(["Sqrt", ["Add", 1, ["Power", "x", 3]]], []),
    undefined,
  );
});

test("the phases of two principal square roots cancel only on a common side of the cut", () => {
  const x2 = ["Power", "x", 2];
  const radicand = (a, b) => ["Subtract", ["Negate", a], ["Multiply", b, x2]];
  const f = [
    "Divide",
    ["Sqrt", radicand("a", "b")],
    ["Sqrt", radicand("c", "d")],
  ];
  const study = eulerProductMoment(f, ["a", "b", "c", "d"]);
  const value = study.value();
  assert.equal(value[0], "Which");
  const proof = study.assess(value);
  assert.equal(proof.status, "proven");
  assert.equal(proof.artifact.degree, 2);
  assert.equal(proof.artifact.slopes.length, 2);
  const domain = JSON.parse(study.premises[0].expression.source.text);
  assert.equal(domain[0], "Or");
  assert.deepEqual(domain[2][1], [
    "Greater",
    ["Multiply", ...proof.artifact.slopes],
    0,
  ]);
  assert.equal(study.assess(value[4]).status, "unchecked");
});
