import test from "node:test";
import assert from "node:assert/strict";
import { integrate, primitiveResult } from "./integrate.ts";
import { binomialLogMoment } from "./binomial-log-moment.ts";
test("the log weight, binomial radius and coordinate are bound to the returned series", async () => {
  const f = [
    "Divide",
    [
      "Power",
      [
        "Add",
        "a",
        ["Multiply", "b", ["Ln", ["Multiply", "c", ["Power", "x", "n"]]]],
      ],
      "p",
    ],
    ["Add", "d", ["Multiply", "e", "x"]],
  ];
  const context = { parameters: ["a", "b", "c", "n", "p", "d", "e"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(value[0], "BinomialKummerMoment");
  assert.equal(trace.steps[0].assessment.status, "proven");
  assert.ok(trace.steps[0].assessment.used.includes("log-winding"));
  assert.ok(trace.steps[0].assessment.used.includes("target-radius"));
  const changed = structuredClone(value);
  changed[6] = 2;
  assert.equal(
    (
      await primitiveResult(
        f,
        changed,
        changed,
        trace.context.received[0],
        context,
      )
    ).trace.steps[0].assessment.status,
    "unchecked",
  );
  assert.equal(
    binomialLogMoment(["Multiply", f, ["Sin", "x"]], context.parameters),
    undefined,
  );
});
test("upper gamma moments bind order, affine argument and lower-gamma normalization", async () => {
  for (const [f, head] of [
    [
      ["Multiply", ["Power", "x", 100], ["Gamma", 3, ["Multiply", "a", "x"]]],
      "LowerGamma",
    ],
    [
      ["Divide", ["Gamma", -3, ["Multiply", "a", "x"]], ["Power", "x", 4]],
      "Gamma",
    ],
    [["Gamma", 2, ["Add", "a", ["Multiply", "b", "x"]]], "LowerGamma"],
  ]) {
    const context = { parameters: ["a", "b"] },
      { value, trace } = await integrate(f, context);
    assert.ok(JSON.stringify(value).includes(head));
    assert.equal(trace.steps[0].assessment.status, "proven");
    assert.equal(
      (
        await primitiveResult(
          f,
          ["Negate", value],
          value,
          trace.context.received[0],
          context,
        )
      ).trace.steps[0].assessment.status,
      "unchecked",
    );
  }
});

test("the hole in a doubly inverted log weight survives normalization", () => {
  const t = ["Add", 2, ["Ln", "x"]];
  const study = binomialLogMoment(
    ["Divide", ["Power", ["Add", 3, "x"], -1], ["Power", t, -1]],
    [],
  );
  assert.ok(study.premises.some((p) => p.id === "original-log-divisor"));
});
