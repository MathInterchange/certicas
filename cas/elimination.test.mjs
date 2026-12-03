import { test } from "node:test";
import assert from "node:assert/strict";
import { polynomialInvariant, checkInvariant } from "./elimination.ts";
import { invariantJobs } from "../benchmarks/elimination.mjs";
test("signed minors check elimination including singular matrices, swaps and formal degree", async () => {
  const examples = [
    [
      {
        kind: "Determinant",
        parameters: [],
        matrix: [
          [0, 1, 0],
          [1, 3, 0],
          [0, 0, 2],
        ],
      },
      -2,
    ],
    [
      {
        kind: "Determinant",
        parameters: ["a"],
        matrix: [
          ["a", 1],
          ["a", 1],
        ],
      },
      0,
    ],
    [
      {
        kind: "Resultant",
        variable: "z",
        parameters: [],
        left: ["Subtract", "z", 2],
        right: ["Subtract", "z", 5],
      },
      -3,
    ],
    [
      {
        kind: "Discriminant",
        variable: "z",
        parameters: ["a"],
        polynomial: ["Add", ["Multiply", "a", "z"], 1],
      },
      1,
    ],
    [
      invariantJobs[1].source,
      ["Subtract", ["Power", "b", 2], ["Multiply", 4, ["Multiply", "a", "c"]]],
    ],
  ];
  for (const [p, v] of examples) {
    const r = await polynomialInvariant(p);
    const receipt = r.trace.context.received[0];
    assert.equal(r.trace.summary.status, "valid");
    assert.equal(
      (await checkInvariant(p, v, receipt)).trace.summary.status,
      "valid",
    );
    const wrong = await checkInvariant(p, ["Add", v, 1], receipt);
    assert.equal(wrong.trace.summary.status, "refuted");
    if (p.kind === "Discriminant" && p.parameters.includes("a"))
      assert.notEqual(
        wrong.trace.steps[0].assessment.evidence.point.a.numerator,
        "0",
      );
  }
});
