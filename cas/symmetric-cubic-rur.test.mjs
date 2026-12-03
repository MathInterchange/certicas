import test from "node:test";
import assert from "node:assert/strict";
import { symmetricCubicRur } from "./symmetric-cubic-rur.ts";
function ideal(n) {
  const xs = Array.from({ length: n }, (_, i) => "x" + (i + 1));
  return {
    order: "grevlex",
    characteristic: 0,
    variables: xs,
    polynomials: xs.map(
      (x) =>
        xs
          .filter((y) => y !== x)
          .map((y) => "10*" + x + "*" + y + "^2")
          .join(" + ") +
        " - 11*" +
        x +
        " + 10",
    ),
  };
}
test("a single rational representation separates all equality partitions", () => {
  const i = ideal(3),
    s = symmetricCubicRur(i),
    v = s.propose().value;
  const proof = s.assess(v);
  assert.equal(proof.status, "proven");
  assert.equal(proof.artifact.complexSolutions, 21);
  for (const changed of [
    { ...v, solutions: [] },
    { ...v, ratioIntervals: v.ratioIntervals.slice(1) },
    { ...v, linear_form: [1, 1, 1, 1] },
    { ...v, param: [v.param[1], v.param[0], v.param[2]] },
  ])
    assert.equal(s.assess(changed).status, "unchecked");
  i.polynomials[0] += " + 1";
  assert.equal(symmetricCubicRur(i), undefined);
});
