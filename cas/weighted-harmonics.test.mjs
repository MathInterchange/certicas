import test from "node:test";
import assert from "node:assert/strict";
import { harmonicMoments } from "./harmonic-moments.ts";
import { waveSubstitution } from "./wave-substitution.ts";
import { integrate } from "./integrate.ts";
const op = (h, a, b) => [h, a, b],
  pow = (a, n) => (n === 1 ? a : op("Power", a, n)),
  angle = op("Add", "a", op("Multiply", "b", "x")),
  weight = pow(op("Add", "d", op("Multiply", "e", "x")), "m");
test("both parities of weighted wave products have an independent multiple-angle identity", () => {
  for (const [sn, cs] of [
    ["Sin", "Cos"],
    ["Sinh", "Cosh"],
  ])
    for (const [i, j] of [
      [1, 2],
      [2, 1],
      [2, 2],
      [3, 3],
    ]) {
      const f = op(
        "Multiply",
        weight,
        op("Multiply", pow([sn, angle], i), pow([cs, angle], j)),
      );
      const p = harmonicMoments(f, ["a", "b", "d", "e", "m"]),
        v = p.value(),
        proof = p.assess(v);
      assert.equal(proof.status, "proven");
      assert.ok(proof.artifact.harmonics.length >= 2);
      assert.equal(p.assess(v[4]).status, "unchecked");
    }
});
test("elementary changes of variable preserve the original poles and the exact differential", async () => {
  for (const [f, guard] of [
    [op("Multiply", "x", pow(["Cos", pow("x", 2)], 7)), undefined],
    [
      op("Divide", pow(["Tan", ["Sqrt", "x"]], 2), ["Sqrt", "x"]),
      ["Greater", "x", 0],
    ],
    [
      op(
        "Divide",
        ["Cos", ["Exp", op("Multiply", -2, "x")]],
        ["Exp", op("Multiply", 2, "x")],
      ),
      undefined,
    ],
    [
      op("Divide", ["Arcsin", op("Divide", 1, "x")], pow("x", 2)),
      ["NotEqual", "x", 0],
    ],
  ]) {
    const p = waveSubstitution(f, []),
      v = p.value();
    assert.equal(p.assess(v).status, "proven");
    if (guard)
      assert.deepEqual(
        JSON.parse(
          p.premises.find((pr) => pr.id === "substitution-domain").expression
            .source.text,
        ),
        guard,
      );
    assert.equal(p.assess(v[2]).status, "unchecked");
    const result = await integrate(f);
    assert.equal(result.trace.summary.status, "valid");
  }
});
