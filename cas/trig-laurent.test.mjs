import test from "node:test";
import assert from "node:assert/strict";
import { trigLaurent } from "./trig-laurent.ts";
import { integrate } from "./integrate.ts";
import { printCandidate } from "../benchmarks/reference.mjs";

const angle = ["Add", "a", ["Multiply", "b", "x"]];
const sin = ["Sin", angle],
  cos = ["Cos", angle];
const pow = (u, n) => (n === 0 ? 1 : n === 1 ? u : ["Power", u, n]);

test("Laurent reductions verify independently for mixed signs and odd and even poles", () => {
  for (let i = -5; i <= 5; i++)
    for (let j = -5; j <= 5; j++) {
      if (i === 0 && j === 0) continue;
      const source = ["Multiply", pow(sin, i), pow(cos, j)];
      const p = trigLaurent(source, ["a", "b"]),
        v = p.value();
      assert.equal(p.assess(v).status, "proven", JSON.stringify([i, j]));
      assert.deepEqual(p.assess(v).used, [
        ...(i < 0 ? ["sine-nonzero"] : []),
        ...(j < 0 ? ["cosine-nonzero"] : []),
      ]);
      assert.ok(printCandidate(v, ["a", "b"]));
    }
});

test("checker binds the flat phase, poles and affine chain factor", () => {
  const source = ["Sec", angle],
    p = trigLaurent(source, ["a", "b"]),
    v = p.value();
  assert.equal(p.assess(v).status, "proven");
  for (const candidate of [
    [...v.slice(0, 2), 0, ...v.slice(3)],
    [...v.slice(0, 4), v[4][1]],
    [
      ...v.slice(0, 4),
      ["Divide", ["Add", v[4][1], ["Multiply", 0, ["Csc", angle]]], "b"],
    ],
    [...v.slice(0, 4), ["Divide", ["Add", v[4][1], sin], "b"]],
    [...v.slice(0, 4), ["Divide", ["Ln", ["Abs", cos]], "b"]],
  ])
    assert.equal(p.assess(candidate).status, "unchecked");
  assert.equal(
    trigLaurent(["Multiply", ["Sec", "x"], ["Sin", angle]], ["a", "b"]),
    undefined,
  );
  assert.equal(trigLaurent(["Sec", ["Power", "x", 2]], []), undefined);
});

test("reciprocal powers retain original poles through cancellation and issue a checked request", async () => {
  const f = ["Multiply", ["Power", ["Tan", angle], -1], ["Tan", angle]];
  const p = trigLaurent(f, ["a", "b"]);
  assert.deepEqual(p.assess(p.value()).used, [
    "sine-nonzero",
    "cosine-nonzero",
  ]);
  const checked = await integrate(["Multiply", ["Sec", angle], sin], {
    parameters: ["a", "b"],
  });
  assert.equal(checked.trace.summary.status, "valid");
  assert.equal(
    checked.trace.steps[0].proposal.request.relation.kind,
    "derivative_equals_input",
  );
  assert.deepEqual(checked.trace.steps[0].assessment.used, ["cosine-nonzero"]);
});

test("hyperbolic recurrence verifies on the hyperbola and needs no nonzero-cosh premise", () => {
  for (let i = -5; i <= 5; i++)
    for (let j = -5; j <= 5; j++) {
      if (i === 0 && j === 0) continue;
      const source = [
          "Multiply",
          pow(["Sinh", angle], i),
          pow(["Cosh", angle], j),
        ],
        p = trigLaurent(source, ["a", "b"]);
      const assessment = p.assess(p.value());
      assert.equal(assessment.status, "proven", JSON.stringify([i, j]));
      assert.deepEqual(assessment.used, i < 0 ? ["sinh-nonzero"] : []);
    }
  const sech = trigLaurent(["Sech", "x"], []);
  assert.equal(sech.assess(["Ln", ["Abs", ["Sinh", "x"]]]).status, "unchecked");
});

test("both odd and even nonnegative powers work without parameters or poles", async () => {
  for (const [m, n] of [
    [2, 4],
    [3, 4],
    [4, 3],
    [3, 3],
  ]) {
    const f = ["Multiply", pow(["Sin", "x"], m), pow(["Cos", "x"], n)];
    const { trace } = await integrate(f);
    assert.deepEqual(trace.steps[0].assessment.used, []);
    assert.equal(trace.steps[0].assessment.status, "proven");
    assert.equal(
      trace.steps[0].proposal.request.relation.kind,
      "derivative_equals_input",
    );
  }
});
