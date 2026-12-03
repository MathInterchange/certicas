import test from "node:test";
import { printCandidate } from "./reference.mjs";
import assert from "node:assert/strict";
import {
  factor,
  integerResult,
  QQ,
  GF,
  polynomialRing,
} from "../cas/factor.ts";
import { assessInteger } from "../cas/integer.ts";
import { render, pin, category } from "./scoreboard.mjs";
const receipt = {
  id: "fixture",
  engine: "fixture",
  version: "1",
  command: "factor(6)",
  representation: "bigint",
};
test("integer API certifies unseen primes, one and multiplicities", async () => {
  for (const n of [1n, 1013n, 1013n ** 2n * 7n]) {
    const r = await factor(n);
    assert.equal(r.trace.summary.status, "valid");
    assert.deepEqual(r.trace.steps[0].assessment.used, []);
  }
  await assert.rejects(factor(0n), RangeError);
});
test("composite bases, bad products and open primality are distinguished", async () => {
  for (const factors of [
    [
      ["2", 1],
      ["3", 2],
    ],
    [["6", 1]],
    [
      ["2", 1],
      ["2", 1],
    ],
  ]) {
    const r = await integerResult(
      6n,
      { factors, unresolved: [] },
      factors,
      receipt,
    );
    assert.equal(r.trace.summary.status, "refuted");
  }
  const p = 2n ** 127n - 1n;
  assert.equal(
    assessInteger(p, { factors: [[String(p), 1]], unresolved: [] }).status,
    "unchecked",
  );
  assert.equal(
    assessInteger(6n, { factors: [], unresolved: ["6"] }).status,
    "unchecked",
  );
});
test("a single factor API preserves the coefficient field and checker obligations", async () => {
  for (const field of [QQ, GF(5)]) {
    const [, x] = polynomialRing(field, "z");
    const r = await factor(x.pow(2).add(1));
    assert.equal(r.trace.summary.status, "valid");
    assert.equal(r.value.factors.length, field === QQ ? 1 : 2);
  }
  const [, x] = polynomialRing(QQ, "t");
  assert.equal(
    (await factor(x.pow(4).add(x).add(1))).trace.summary.status,
    "incomplete",
  );
});
test("unmeasured cases, failed runs and certified results use distinct columns", () => {
  const row = {
    pin,
    family: "C",
    index: 2,
    mode: "kernel",
    outcome: "answer",
    benchmarkVerdict: "verified",
    trace: { summary: { status: "valid" } },
  };
  assert.match(
    render([row]),
    /\| C \| 13 \| 1 \| 0 \| 0 \| 0 \| 0 \| 0 \| 0 \| 12 \|/,
  );
  assert.match(
    render([{ ...row, family: "D", index: 13, outcome: "unsupported" }]),
    /D · Calculus and differential equations \| 6 \| 0 \/ 6 \| 0 \/ 5 \| 0 \/ 6/,
  );
  assert.throws(() => render([row, row]));
  assert.equal(category({ ...row, outcome: "timeout" }), "noAnswer");
  assert.equal(
    category({ ...row, trace: { summary: { status: "incomplete" } } }),
    "solvedUnchecked",
  );
});

test("numerical and mathematical failures retain separate outcomes", () => {
  const row = {
    outcome: "answer",
    trace: { summary: { status: "incomplete" } },
  };
  assert.equal(
    category({ ...row, benchmarkVerdict: "unverified" }),
    "unverified",
  );
  const proven = { ...row, trace: { summary: { status: "valid" } } };
  assert.equal(category({ ...proven, benchmarkVerdict: "unverified" }), "certifiedUngraded");
  assert.equal(category({ ...proven, benchmarkVerdict: "unsolved",
    benchmarkEvidence: { note: "reference has no closed form; returned unevaluated" } }), "certifiedUngraded");
  assert.equal(category({ ...proven, benchmarkVerdict: "unsolved" }), "incomplete");
  assert.equal(
    category({ ...row, benchmarkVerdict: "verified_numeric" }),
    "solvedUnchecked",
  );
});

test("selecting an earlier power proposal keeps the rejected fallback in call order", async () => {
  const { withRoute } = await import("./route.mjs");
  const { integrate, primitiveResult } = await import("../cas/integrate.ts");
  const input = ["Power", "x", "m"],
    context = { parameters: ["m"] };
  const retained = await integrate(input, context);
  const a = retained.trace.context.received[0];
  const shifted = structuredClone(retained.value);
  shifted[4][1] = ["Power", "x", ["Add", "m", 1]];
  const first = await primitiveResult(
    input,
    shifted,
    { value: shifted },
    a,
    context,
  );
  const b = {
    ...a,
    id: "compute-engine",
    engine: "Compute Engine",
    command: "integrate",
  };
  const later = {
    outcome: "answer",
    value: ["Divide", 1, 0],
    assessment: "refuted",
  };
  const trace = await withRoute(first.trace, [a, b], [first, later], 0);
  assert.deepEqual(
    trace.context.received.map((r) => r.engine),
    ["checked-cas", "Compute Engine"],
  );
  assert.equal(trace.steps[0].receipt, a.id);
  assert.deepEqual(JSON.parse(trace.context.received[1].native[0].text), later);
  assert.equal(trace.summary.status, "incomplete");
});

test("extended input fixtures retain function arities, formal orders and the pinned diagnostic", async () => {
  const { readFileSync } = await import("node:fs");
  const archive = readFileSync(
    new URL("./results/comparison.jsonl", import.meta.url),
    "utf8",
  )
    .trim()
    .split("\n")
    .map(JSON.parse);
  const rows = archive.filter(
    (r) => r.fixture?.translator === "extended-mathjson/1",
  );
  const heads = (node, name) =>
    Array.isArray(node)
      ? [
          ...(node[0] === name ? [node] : []),
          ...node.slice(1).flatMap((child) => heads(child, name)),
        ]
      : [];
  for (const row of rows) {
    assert.ok(row.fixture.pinnedConversionError);
    assert.ok(row.attempts.length);
  }
  const get = (id) =>
    rows.find((r) => r.index === id && r.mode === "kernel").input;
  assert.deepEqual(heads(get(608), "FormalDerivativeAt"), [
    ["FormalDerivativeAt", -2, ["f", "x"]],
  ]);
  assert.deepEqual(
    heads(get(607), "FormalDerivativeAt").map((n) => n[2][0]),
    ["f", "g"],
  );
  assert.deepEqual(
    heads(get(609), "FormalDerivativeAt")
      .map((n) => n[1])
      .slice(0, 4),
    ["m", 1, "m", ["Add", 1, "m"]],
  );
  assert.equal(heads(get(616), "ExpIntegralE")[0].length, 3);
  assert.equal(heads(get(618), "ExpIntegralEi")[0].length, 2);
  assert.deepEqual(heads(get(630), "HurwitzZeta")[0].slice(1), [
    "s",
    ["Add", "a", ["Multiply", "b", "x"]],
  ]);
  const families = {
    612: "Erfi",
    613: "FresnelC",
    619: "SinIntegral",
    620: "CosIntegral",
    622: "SinhIntegral",
    623: "CoshIntegral",
    631: "PolyLog",
    634: "LambertW",
  };
  for (const [id, head] of Object.entries(families))
    assert.ok(heads(get(+id), head).length, head);
});

test("an extension-field proposal is checked in its requested embedding", async () => {
  const { extensionJob, extensionResult } = await import(
    "./extension-factors.mjs"
  );
  const receipt = {
    id: "e",
    engine: "Compute Engine",
    version: "test",
    command: "Factor",
    representation: "MathJSON",
  };
  const raw = [
    "Power",
    ["Add", ["Power", "x", 2], ["Multiply", ["Sqrt", 2], "x"], 1],
    2,
  ];
  const altered = await extensionResult(extensionJob.source, raw, receipt);
  assert.equal(altered.trace.summary.status, "refuted");
  assert.notEqual(
    altered.trace.steps[0].assessment.evidence.point.x.numerator,
    "0",
  );
});

test("integration priorities count unresolved native claims once across modes and reorderings", async () => {
  const { rankedIntegrals } = await import("./integration-priorities.mjs");
  const row = {
    family: "F",
    index: 1,
    mode: "kernel",
    input: ["Multiply", "a", ["Sin", "x"]],
    benchmarkVerdict: "verified_numeric",
    trace: { summary: { status: "incomplete" } },
  };
  const groups = rankedIntegrals([
    row,
    { ...row, mode: "kernel-with-fallback" },
    { ...row, trace: { summary: { status: "valid" } }, index: 2 },
    { ...row, index: 3, mode: "compute-engine" },
    {
      ...row,
      family: "H",
      index: 3,
      input: ["Multiply", ["Sin", "x"], ["Multiply", "a", "b"]],
      benchmarkVerdict: "unsolved",
    },
  ]);
  assert.deepEqual(
    groups.map((g) => [g.F, g.H, g.passesUnchecked, g.ids]),
    [[2, 1, 2, ["F1", "F2", "H3"]]],
  );
});

test("the numerical printer preserves signed bases and negated negative parameters", () => {
  assert.equal(printCandidate(["Negate", -1]), "(-(-1))");
  assert.equal(printCandidate(["Power", -2, 2]), "((-2)^2)");
  assert.equal(printCandidate(["Subtract", 3, -2]), "(3-(-2))");
});

test("F608 has a statement-level disposition across backends", () => {
  const fixture = { original: "cos(a+b*x)*Derivative(-2)(f)(x)" };
  const row = { pin, family: "F", index: 608, fixture, outcome: "unsupported" };
  for (const mode of ["kernel", "kernel-with-fallback", "compute-engine"])
    assert.equal(category({ ...row, mode }), "underdetermined");
  for (const other of [{ index: 607 }, { pin: "another" }, { fixture: {} }])
    assert.equal(category({ ...row, ...other }), "unsupported");
});
