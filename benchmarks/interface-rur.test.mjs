import { test } from "node:test";
import assert from "node:assert/strict";
import { createRequire } from "node:module";
import {
  assessRurLifting,
  evaluateInterface,
  interfaceApplicability,
  judgeInterface,
  rurJobs,
  replayInterface,
} from "./interface-rur.mjs";

const checkout = process.env.BENCHMARK_CHECKOUT;
test(
  "pinned system names, source polynomial strings and adapter capabilities",
  { skip: !checkout },
  async () => {
    const j = rurJobs(checkout);
    assert.deepEqual(
      j.map((a) => a.original),
      ["katsura5 over Q", "cyclic5 over Q", "eco7 over Q", "noon5 over Q"],
    );
    assert.deepEqual(
      j.map((a) => a.source.variables.length),
      [6, 5, 7, 5],
    );
    assert.equal(j[2].source.polynomials[5], "x6*x7 - 6");
    assert.deepEqual(j[1].source.command[2], [
      "List",
      "z1",
      "z2",
      "z3",
      "z4",
      "z5",
    ]);
    const vars = j[0].source.variables;
    const miss = assessRurLifting(j[0].source, {
      vars,
      linear_form: [],
      elim: [1, 1],
      denom: [1],
      param: vars.slice(1).map(() => [0]),
      solutions: [],
    });
    assert.equal(miss.status, "refuted");
    assert.equal(miss.point.x0.numerator, "1");
    const a = interfaceApplicability(checkout);
    assert.equal(a.length, 21);
    assert.deepEqual(
      a.filter((v) => v.applicable).map((v) => v.index),
      [1, 2, 3, 4, 5, 6, 7, 8],
    );
    assert.equal(a.find((v) => v.id === "A_interfaces6").input, "(x+2*y)^2");
    for (const v of a.filter((v) => !v.applicable)) {
      const fail = () =>
        assert.fail("inapplicable paths must never call an engine");
      const r = await evaluateInterface(
        { source: v.source, mode: "compute-engine" },
        fail,
        fail,
      );
      assert.equal(r.outcome, "inapplicable");
      assert.equal(r.interfaceTiming, undefined);
    }
  },
);
test("object and text expansion measure the call and replay the exact result separately", async () => {
  const { ComputeEngine } = createRequire(
    new URL(
      "../prototypes/polynomial-factorization/package.json",
      import.meta.url,
    ),
  )("@cortex-js/compute-engine");
  const source = {
    command: ["Expand", ["Power", ["Subtract", "x", "y"], 3]],
    domains: { x: "real", y: "real" },
    relation: "defined_and_equal",
  };
  for (const path of ["text", "object"]) {
    const s = {
      ...source,
      interface: { path, input: "(x-y)^3", applicable: true },
    };
    for (const mode of ["kernel", "kernel-with-fallback", "compute-engine"]) {
      const attempts = [];
      const r = await evaluateInterface(
        { source: s, mode, budgetMs: 1000 },
        () => ({ engine: new ComputeEngine(), version: "fixture" }),
        (receipt) => attempts.push(receipt),
      );
      assert.equal(r.outcome, "answer");
      assert.equal(r.trace.summary.status, "valid");
      assert.deepEqual(
        JSON.parse(r.trace.steps[0].proposal.request.input.source.text),
        s,
      );
      assert.equal(r.benchmarkVerdict, "verified_numeric");
      assert.equal(attempts.length, 1);
      assert.ok(r.interfaceTiming.nanoseconds > 0);
      assert.equal(r.interfaceTiming.path, path);
      assert.equal(
        (await replayInterface(s, r.value, attempts[0])).trace.summary.status,
        "valid",
      );
    }
  }
  assert.equal(judgeInterface(source.command[1], 0), "wrong");
  assert.equal(
    judgeInterface(source.command[1], source.command[1]),
    "verified_numeric",
  );
});
test("rational lifting certifies each forward identity and keeps completeness open", () => {
  const source = {
    command: [
      "RationalUnivariateRepresentation",
      ["List", ["Subtract", ["Power", "x", 2], 2], ["Subtract", "y", "x"]],
      ["List", "x", "y"],
      "RationalNumbers",
    ],
  };
  const candidate = {
    vars: ["y", "x"],
    linear_form: [],
    elim: [-2, 0, 1],
    denom: [2, 1],
    param: [[2, 2]],
    solutions: [],
  };
  assert.equal(assessRurLifting({...source,premises:[["Greater","x",1]]},candidate).artifact,undefined);
  const result = assessRurLifting(source, candidate);
  assert.equal(result.status, "unchecked");
  assert.equal(result.artifact.liftingIdentities, "proven");
  assert.deepEqual(result.open, [
    "all_system_solutions_represented",
    "real_root_isolation_and_matching",
  ]);
  // The producer's omitted parameter coordinate is recovered via its own order.
  const perm = assessRurLifting(source, {
    ...candidate,
    vars: ["x", "y"],
    parameter_index: 1,
  });
  assert.equal(perm.artifact.separatingCoordinate, "x");
  for (const mutation of [
    { param: [[3, 2]] },
    { denom: [-2, 0, 1] },
    { elim: [0, 0, 1] },
    { linear_form: [1, 1] },
  ])
    assert.equal(
      assessRurLifting(source, { ...candidate, ...mutation }).artifact,
      undefined,
    );
});
