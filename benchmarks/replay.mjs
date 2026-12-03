import { scaleJobs, replayScale } from "./i-scale.mjs";
import { groebnerBenchmark } from "../cas/groebner.ts";
import { gJobs, replayG } from "./g-systems.mjs";
import {
  rurJobs,
  interfaceApplicability,
  replayInterface,
  judgeInterface,
} from "./interface-rur.mjs";
import { remainingBJobs, judgeBOperation } from "./b-remaining.mjs";
import { dRequests } from "./d-requests.mjs";
import { eRequests } from "./e-requests.mjs";
import { checkCoverage, nativeCoverage } from "./coverage-probe.mjs";
import { surdJobs, replaySurd } from "./surds.mjs";
import { partitionJob, replayPartitions } from "./partitions.mjs";
import { invariantJobs, replayInvariant } from "./elimination.mjs";
import { odeJob, replayODE, systemJob, replaySystem } from "./ode.mjs";
import { extensionJob, extensionResult } from "./extension-factors.mjs";
import { sumJobs } from "./sums.mjs";
import { sumResult } from "../cas/summation.ts";
import { referenceJobs } from "./reference.mjs";
import { assumptionJob } from "./assumptions.mjs";
import { checkSqrtSquare } from "../cas/real-sign.ts";
import { createRequire } from "node:module";
import {
  dPolynomial,
  suitePolynomials,
  suitePrimitives,
} from "./coverage-inputs.mjs";
import { withRoute } from "./route.mjs";
import { translate, verifyCE, primitiveJobs } from "./primitives.mjs";
import { primitiveResult } from "../cas/integrate.ts";
// Re-assess the archived integer proposals and their exact input bindings offline.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { integerResult } from "../cas/factor.ts";
import { polynomialJobs, validateB } from "./polynomials.mjs";
import { families, modes, pin, render, category } from "./scoreboard.mjs";
import cases from "../prototypes/integer-factorization/cases.json" with { type: "json" };
const allRows = readFileSync(
  new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
)
  .trim()
  .split("\n")
  .filter(Boolean)
  .map(JSON.parse);
const baseline = process.argv
  .find((arg) => arg.startsWith("--certified-baseline="))
  ?.split("=")[1];
let rows = allRows;
if (baseline !== undefined) {
  if (!/^[a-f0-9]{7,40}$/.test(baseline))
    throw Error("Expected a Git commit hash for the regression cohort");
  const { execFileSync } = await import("node:child_process");
  const snapshot = (name) =>
    execFileSync("git", ["show", baseline + ":benchmarks/results/" + name], {
      maxBuffer: 256 * 1024 * 1024,
      encoding: "utf8",
    })
      .trimEnd()
      .split("\n")
      .filter(Boolean)
      .map(JSON.parse);
  const scope = new Set(
    snapshot("stencil-domains.jsonl")
      .filter((r) => r.mode === "kernel" && r.scope === "covered")
      .map((r) => r.case + "/" + r.binding),
  );
  const cohort = new Set(
    snapshot("comparison.jsonl")
      .filter((r) => {
        if (
          r.pin !== pin ||
          r.mode !== "kernel" ||
          r.family.startsWith("A_") ||
          r.trace?.summary.status !== "valid" ||
          !["verified", "verified_numeric"].includes(r.benchmarkVerdict)
        )
          return false;
        return (
          !["F", "H"].includes(r.family) ||
          scope.has(
            r.family +
              r.index +
              "/" +
              r.trace.steps.at(-1).assessment.evidence.binding,
          )
        );
      })
      .map((r) => r.family + r.index),
  );
  assert.ok(cohort.size, "Empty regression cohort");
  rows = allRows.filter(
    (r) => r.mode === "kernel" && cohort.has(r.family + r.index),
  );
  assert.equal(rows.length, cohort.size);
  for (const r of rows)
    assert.equal(
      category(r),
      "certified",
      r.family + r.index + " lost its certified pass",
    );
}
if (process.argv.includes("--require-complete")) {
  const keys = new Set(
    allRows.map((r) => [r.family, r.index, r.mode].join("/")),
  );
  for (const [family, total] of Object.entries(families))
    for (let i = 1; i <= total; i++)
      for (const mode of modes)
        assert.ok(
          keys.has([family, i, mode].join("/")),
          "Missing " + family + i + " in " + mode,
        );
}
// Regeneration is optional so certificate replay remains offline without Julia.
if (process.argv.includes("--verify-inventory")) {
  const { execFileSync } = await import("node:child_process");
  const git = (...args) =>
    execFileSync("git", ["-C", process.env.BENCHMARK_CHECKOUT, ...args], {
      encoding: "utf8",
    }).trimEnd();
  const generator = git("rev-parse", pin + ":I_scale/inputs.jl");
  for (const job of scaleJobs)
    if (job.source.tree) assert.equal(job.source.tree.generator, generator);
  const names = [
    ...git("show", pin + ":B_cas/problems.jl").matchAll(
      /^    P\(("(?:[^"\\]|\\.)*")/gm,
    ),
  ].map((m) => JSON.parse(m[1]));
  for (const job of remainingBJobs)
    assert.equal(job.original, names[job.index - 1]);
  for (const job of [...gJobs(), ...rurJobs(), ...interfaceApplicability()]) {
    for (const row of rows.filter(
      (r) => r.family === job.family && r.index === job.index,
    ))
      assert.deepEqual(row.input, job.source);
  }
  const { coverageInventory } = await import("./coverage-inventory.mjs");
  assert.deepEqual(
    coverageInventory(process.env.BENCHMARK_CHECKOUT),
    JSON.parse(
      readFileSync(
        new URL("./results/coverage-inventory.json", import.meta.url),
        "utf8",
      ),
    ),
  );
  const { integrationInventory } = await import("./integration-inventory.mjs");
  const jobs = new Map(integrationInventory().map((j) => [j.id, j]));
  for (const r of rows.filter((r) => r.fixture)) {
    const j = jobs.get(r.family + r.index);
    assert.deepEqual(r.fixture, JSON.parse(JSON.stringify(j.fixture)));
    assert.deepEqual(r.input, j.source);
    assert.deepEqual(r.parameters, j.parameters);
  }
}
const sameJson = (value) => JSON.parse(JSON.stringify(value));
let certified = 0;
for (const r of rows.filter(
  (r) => r.family === "C" || (r.family === "D" && r.index === 21),
)) {
  assert.equal(r.input, cases[r.family === "D" ? 12 : r.index - 1].source);
  if (r.outcome !== "answer") {
    assert.equal(r.trace, undefined);
    continue;
  }
  const trace = r.trace;
  const [step] = trace.steps;
  const { premises, ...receipt } = trace.context.received[0];
  const raw = JSON.parse(step.proposal.raw.text);
  const primePowers =
    receipt.engine === "checked-cas"
      ? raw.factors.map(({ p, exponent }) => [p, exponent])
      : raw.slice(1).map(([, p, e]) => [String(p.num ?? p), e]);
  const value = { factors: primePowers, unresolved: raw.unresolved ?? [] };
  const replay = await integerResult(BigInt(r.input), value, raw, receipt);
  assert.deepEqual(r.value, value);
  assert.deepEqual(trace, sameJson(replay.trace));
  if (trace.summary.status === "valid") certified++;
}
for (const row of rows.filter((r) =>
  sumJobs.some((j) => j.id === r.family + r.index),
)) {
  const fixture = sumJobs.find((j) => j.id === row.family + row.index);
  assert.deepEqual(row.input, fixture.source);
  if (row.outcome !== "answer") continue;
  const step = row.trace.steps[0];
  const receipt = row.trace.context.received.find((a) => a.id === step.receipt);
  const raw = JSON.parse(step.proposal.raw.text);
  const checked = await sumResult(row.input, translate(raw), receipt, raw);
  assert.deepEqual(row.value, checked.value);
  assert.deepEqual(
    row.trace,
    sameJson(
      await withRoute(
        checked.trace,
        row.attempts,
        row.intermediate,
        row.selectedAttempt,
      ),
    ),
  );
}
for (const row of rows.filter((r) => r.family + r.index === extensionJob.id)) {
  assert.deepEqual(row.input, extensionJob.source);
  if (row.outcome !== "answer") continue;
  const step = row.trace.steps[0],
    raw = JSON.parse(step.proposal.raw.text);
  const receipt = row.trace.context.received.find((r) => r.id === step.receipt);
  const replay = await extensionResult(row.input, raw, receipt);
  assert.deepEqual(row.value, replay.value);
  assert.deepEqual(
    row.trace,
    sameJson(
      await withRoute(
        replay.trace,
        row.attempts,
        row.intermediate,
        row.selectedAttempt,
      ),
    ),
  );
}
const replayJobs = new Map(
  [
    [odeJob, replayODE],
    [systemJob, replaySystem],
    [partitionJob, replayPartitions],
    ...invariantJobs.map((job) => [job, replayInvariant]),
    ...surdJobs.map((job) => [job, replaySurd]),
  ].map(([job, check]) => [job.id, { job, check }]),
);
for (const row of rows) {
  const entry = replayJobs.get(row.family + row.index);
  if (!entry) continue;
  const { job, check } = entry;
  assert.deepEqual(row.input, job.source);
  if (row.outcome !== "answer") continue;
  const step = row.trace.steps[0],
    raw = JSON.parse(step.proposal.raw.text);
  const receipt = row.trace.context.received.find((a) => a.id === step.receipt);
  const checked = await check(row.input, raw, receipt);
  assert.deepEqual(row.value, checked.value);
  assert.deepEqual(
    row.trace,
    sameJson(
      await withRoute(
        checked.trace,
        row.attempts,
        row.intermediate,
        row.selectedAttempt,
      ),
    ),
  );
}
const coverage = new Map(
  [...dRequests, ...eRequests, ...remainingBJobs].map((job) => [job.id, job]),
);
for (const row of rows) {
  const job = coverage.get(row.family + row.index);
  if (!job && row.family !== "J") continue;
  const source = job?.source ?? row.input;
  assert.deepEqual(row.input, source);
  if (row.outcome !== "answer") continue;
  const step = row.trace.steps[0];
  const receipt = row.trace.context.received.find(
    (item) => item.id === step.receipt,
  );
  const raw = JSON.parse(step.proposal.raw.text);
  if (job?.operation === "b_algebra")
    assert.equal(row.benchmarkVerdict, judgeBOperation(job, raw));
  const decode =
    receipt.engine === "checked-cas" && nativeCoverage(source)?.decodeNative;
  const candidate = decode ? decode(raw) : raw;
  const checked = await checkCoverage(
    source,
    candidate,
    receipt,
    {
      input: step.proposal.request.input.latex,
      output: step.proposal.value.latex,
      premises: row.trace.context.premises.map((p) => p.expression.latex),
    },
    raw,
  );
  assert.deepEqual(row.value, checked.value);
  assert.deepEqual(
    row.trace,
    sameJson(
      await withRoute(
        checked.trace,
        row.attempts,
        row.intermediate,
        row.selectedAttempt,
      ),
    ),
  );
}
for (const row of rows.filter(
  (r) => r.family === "G" && r.outcome === "answer",
)) {
  const step = row.trace.steps[0];
  const raw = JSON.parse(step.proposal.raw.text);
  const receipt = row.trace.context.received.find((a) => a.id === step.receipt);
  const checked = await replayG(row.input, raw, receipt);
  assert.equal(row.benchmarkVerdict, groebnerBenchmark(row.input, raw));
  assert.deepEqual(row.value, checked.value);
  assert.deepEqual(
    row.trace,
    sameJson(
      await withRoute(
        checked.trace,
        row.attempts,
        row.intermediate,
        row.selectedAttempt,
      ),
    ),
  );
}
for (const row of rows.filter(
  (r) => r.family === "I" || r.family.startsWith("A_"),
)) {
  const scale = row.family === "I";
  if (scale) assert.deepEqual(row.input, scaleJobs[row.index - 1].source);
  if (row.outcome === "inapplicable") {
    assert.equal(row.input.interface.applicable, false);
    assert.equal(row.attempts.length, 0);
    assert.equal(row.interfaceTiming, undefined);
  }
  if (row.outcome !== "answer") continue;
  const step = row.trace.steps[0],
    receipt = row.trace.context.received.find((a) => a.id === step.receipt),
    raw = JSON.parse(step.proposal.raw.text);
  const checked = await (scale ? replayScale : replayInterface)(
    row.input,
    raw,
    receipt,
  );
  assert.equal(
    row.benchmarkVerdict,
    scale
      ? checked.benchmarkVerdict
      : judgeInterface(row.input.command[1], raw),
  );
  assert.deepEqual(row.value, checked.value);
  assert.deepEqual(
    row.trace,
    sameJson(
      await withRoute(
        checked.trace,
        row.attempts,
        row.intermediate,
        row.selectedAttempt,
      ),
    ),
  );
}
let polynomials = 0;
for (const r of rows.filter(
  (row) =>
    ((row.family === "B" && row.index >= 7 && row.index <= 14) ||
      row.family + row.index === "D1" ||
      suitePolynomials.some((j) => j.id === row.family + row.index)) &&
    row.outcome === "answer",
)) {
  assert.deepEqual(
    r.input,
    [...polynomialJobs, ...suitePolynomials, dPolynomial].find(
      (job) => job.id === r.family + r.index,
    ).source,
  );
  const raw = JSON.parse(r.trace.steps[0].proposal.raw.text);
  const { premises, ...receipt } = r.trace.context.received.find(
    (a) => a.id === r.trace.steps[0].receipt,
  );
  const replay = await validateB(r.input, raw, receipt);
  assert.deepEqual(
    sameJson(
      await withRoute(
        replay.trace,
        r.attempts,
        r.intermediate,
        r.selectedAttempt,
      ),
    ),
    r.trace,
  );
  assert.deepEqual(sameJson(replay.value), r.value);
  if (r.trace.summary.status === "valid") polynomials++;
}
const requireCE = createRequire(
  new URL(
    "../prototypes/polynomial-factorization/package.json",
    import.meta.url,
  ),
);
const engine = new (requireCE("@cortex-js/compute-engine").ComputeEngine)();
let primitiveCount = 0;
for (const r of rows.filter(
  (r) =>
    ((r.family === "B" && r.index >= 15 && r.index <= 26) ||
      ["F", "H"].includes(r.family) ||
      suitePrimitives.some((j) => j.id === r.family + r.index)) &&
    r.outcome === "answer",
)) {
  const fixture = [...primitiveJobs, ...referenceJobs, ...suitePrimitives].find(
    (j) => j.family === r.family && j.index === r.index,
  );
  assert.deepEqual(
    r.input,
    fixture ? fixture.source : translate(r.fixture.mathjson),
  );
  if (r.fixture) assert.equal(r.fixture.variable, "x");
  const step = r.trace.steps[0],
    raw = JSON.parse(step.proposal.raw.text);
  const { premises, ...receipt } = r.trace.context.received.find(
    (a) => a.id === step.receipt,
  );
  const context = {
    parameters: r.parameters,
    ...r.trace.context.settings["checked-cas"],
  };
  if (fixture) assert.deepEqual(r.parameters, fixture.parameters);
  const replay =
    receipt.engine === "Compute Engine"
      ? await verifyCE(r.input, raw, receipt, engine, context)
      : await primitiveResult(r.input, raw.value, raw, receipt, context);
  const trace = await withRoute(
    replay.trace,
    r.attempts,
    r.intermediate,
    r.selectedAttempt,
  );
  assert.deepEqual(sameJson(trace), r.trace);
  assert.deepEqual(sameJson(replay.value), r.value);
  if (trace.summary.status === "valid") primitiveCount++;
}
console.log(primitiveCount + " primitive certificates replayed");
console.log(polynomials + " polynomial certificates replayed");
for (const r of rows.filter(
  (r) => r.family === "D" && r.index === 22 && r.outcome === "answer",
)) {
  assert.deepEqual(r.input, assumptionJob.source);
  const step = r.trace.steps[0],
    raw = JSON.parse(step.proposal.raw.text),
    receipt = r.trace.context.received[0];
  const replay = await checkSqrtSquare("x", r.input.premises, raw, receipt);
  assert.deepEqual(r.trace, sameJson(replay.trace));
  assert.deepEqual(replay.value, r.value);
}
assert.equal(
  render(allRows),
  readFileSync(new URL("./SCOREBOARD.md", import.meta.url), "utf8"),
);
console.log(
  certified +
    " stored integer certificates replayed; scoreboard matches raw records",
);

if (baseline)
  console.log(
    rows.length +
      " certified kernel cases retained and replayed from " +
      baseline,
  );
