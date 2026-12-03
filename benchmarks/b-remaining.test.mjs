import test from "node:test";
import assert from "node:assert/strict";
import { createRequire } from "node:module";
import {
  remainingBJobs,
  nativeBOperation,
  judgeBOperation,
} from "./b-remaining.mjs";

const requireCE = createRequire(
  new URL(
    "../prototypes/polynomial-factorization/package.json",
    import.meta.url,
  ),
);
const { ComputeEngine } = requireCE("@cortex-js/compute-engine");
const job = (id) => remainingBJobs.find((j) => j.id === id);

test("all fourteen original commands yield certified native and Compute Engine proposals", () => {
  assert.deepEqual(
    remainingBJobs.map((j) => j.index),
    [1, 2, 3, 4, 5, 6, 27, 28, 29, 30, 31, 32, 33, 34],
  );
  for (const j of remainingBJobs) {
    const engine = new ComputeEngine();
    for (const [name, type] of Object.entries(j.source.domains))
      engine.declare(name, type);
    const proposal = nativeBOperation(j.source);
    const independentlyProduced = engine.box(j.source.command).evaluate().json;
    for (const candidate of [proposal.value, independentlyProduced]) {
      assert.equal(proposal.assess(candidate).status, "proven", j.id);
      assert.equal(
        judgeBOperation(j, candidate),
        j.index < 7 ? "verified" : "verified_numeric",
        j.id,
      );
    }
  }
});

test("expanding requires actual collection in addition to equality", () => {
  const j = job("B1"),
    kernel = nativeBOperation(j.source),
    input = j.source.command[1];
  assert.equal(kernel.assess(input).status, "unchecked");
  assert.equal(judgeBOperation(j, input), "unsolved");
  const incorrect = ["Add", kernel.value, 1];
  const rejection = kernel.assess(incorrect);
  assert.equal(rejection.status, "refuted");
  assert.deepEqual(Object.keys(rejection.point), ["x", "y"]);
  assert.equal(judgeBOperation(j, incorrect), "wrong");
});

test("a new removable pole stays open even when all three sample values agree", () => {
  const j = job("B27"),
    kernel = nativeBOperation(j.source),
    x = "x";
  const candidate = ["Divide", ["Multiply", ["Add", x, 1], x], x];
  assert.equal(judgeBOperation(j, candidate), "verified_numeric");
  assert.equal(kernel.assess(candidate).status, "unchecked");
  assert.equal(kernel.assess(["Add", x, 1]).status, "proven");
  assert.equal(kernel.assess(j.source.command[1]).status, "proven");
  const wrong = kernel.assess(2);
  assert.equal(wrong.status, "refuted");
  assert.notEqual(wrong.point.x.numerator, wrong.point.x.denominator);
});

test("the checker records positivity and refuses unsupplied denominator conditions", () => {
  const exp = nativeBOperation(job("B31").source);
  assert.deepEqual(exp.assess("x").artifact.positive, ["x"]);
  const pyth = nativeBOperation(job("B28").source);
  assert.equal(pyth.assess(["Divide", "x", "x"]).status, "unchecked");
  assert.equal(
    pyth.assess(["Divide", ["Cos", "x"], ["Cos", "x"]]).status,
    "unchecked",
  );
  assert.equal(pyth.assess(1).status, "proven");
  const tan = nativeBOperation(job("B29").source);
  assert.equal(tan.assess(0).status, "proven");
  assert.deepEqual(tan.assess(0).artifact.nonzero, [["Cos", "x"]]);
});

test("numbers agreeing at the three benchmark points cannot prove an identity", () => {
  const j = job("B31"),
    t = [
      "Divide",
      [
        "Multiply",
        ["Subtract", ["Multiply", 100, "x"], 37],
        ["Add", ["Multiply", 100, "x"], 153],
        ["Subtract", ["Multiply", 100, "x"], 211],
      ],
      1000000,
    ];
  const candidate = ["Add", "x", t];
  assert.equal(judgeBOperation(j, candidate), "verified_numeric");
  const assessment = nativeBOperation(j.source).assess(candidate);
  assert.equal(assessment.status, "refuted");
  assert.ok(BigInt(assessment.point.x.numerator) > 0n);
});

test("rejects fabricated contexts and malformed expressions prior to rewriting", () => {
  const base = job("B27").source;
  for (const patch of [
    { domains: {} },
    { domains: { x: "complex" } },
    { domains: [1] },
    { premises: {} },
    { premises: [["Greater", "x", 5]] },
    { settings: { complex_mode: true } },
    { relation: "implies" },
    { command: ["Simplify", ["Square", "x", 9]] },
  ]) {
    assert.equal(nativeBOperation({ ...base, ...patch }), undefined);
  }
  assert.equal(
    nativeBOperation(base).assess(["Square", "x", 0]).status,
    "unchecked",
  );
});
test("cancellation keeps both original holes in the evidence", () => {
  const v = "v",
    pair = ["Multiply", ["Subtract", v, 1], ["Add", v, 1]],
    src = {
      command: ["Simplify", ["Divide", ["Multiply", pair, v], pair]],
      domains: { v: "real" },
    };
  const job = nativeBOperation(src);
  assert.equal(job.value, "v");
  const certified = job.assess("v");
  assert.equal(certified.status, "proven");
  assert.deepEqual(certified.artifact.nonzero, [["Add", ["Power", v, 2], -1]]);
  assert.equal(job.assess(["Divide", ["Power", v, 2], v]).status, "unchecked");
  const cos = ["Cos", v],
    sin = ["Sin", v];
  const alternate = nativeBOperation({
    command: ["Simplify", ["Subtract", ["Tan", v], ["Divide", sin, cos]]],
    domains: { v: "real" },
  });
  assert.deepEqual(alternate.assess(0).artifact.nonzero, [cos]);
});
