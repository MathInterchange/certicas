import { scaleJobs } from "./i-scale.mjs";
import { gJobs } from "./g-systems.mjs";
import { rurJobs, interfaceApplicability } from "./interface-rur.mjs";
import { remainingBJobs, judgeBOperation } from "./b-remaining.mjs";
import { verifyCoverage } from "./coverage-oracle.mjs";
import { dRequests } from "./d-requests.mjs";
import { eRequests } from "./e-requests.mjs";
import { surdJobs } from "./surds.mjs";
import { partitionJob } from "./partitions.mjs";
import { invariantJobs } from "./elimination.mjs";
import { odeJob, systemJob } from "./ode.mjs";
import { extensionJob } from "./extension-factors.mjs";
import { fork } from "node:child_process";
import { readFileSync, writeFileSync, renameSync } from "node:fs";
import { cpus } from "node:os";
import { fileURLToPath } from "node:url";
import { polynomialJobs } from "./polynomials.mjs";
import {
  families as workloadFamilies,
  modes,
  pin,
  render,
} from "./scoreboard.mjs";
import cases from "../prototypes/integer-factorization/cases.json" with { type: "json" };
const distinct = [1, 4, 6, 6, 1, 3, 30, 8, 2, 2, 2, 2, 2];
const budgetMs = Number(process.env.CASE_BUDGET_MS ?? 120000);
if (!Number.isSafeInteger(budgetMs) || budgetMs < 1 || budgetMs > 2147483647)
  throw RangeError("Invalid wall-clock budget");
const path = fileURLToPath(
  new URL("./results/comparison.jsonl", import.meta.url),
);
const rows = readFileSync(path, "utf8")
  .trim()
  .split("\n")
  .filter(Boolean)
  .map((s) => JSON.parse(s));
import { withRoute } from "./route.mjs";
import { sumJobs } from "./sums.mjs";
import {
  dPolynomial,
  suitePolynomials,
  suitePrimitives,
} from "./coverage-inputs.mjs";
import { primitiveJobs } from "./primitives.mjs";
import { assumptionJob } from "./assumptions.mjs";
import { integrationInventory } from "./integration-inventory.mjs";
import { referenceJobs, referenceSetup } from "./reference.mjs";
const jobs = cases.map((c, i) => ({
  ...c,
  family: "C",
  index: i + 1,
  distinct: distinct[i],
}));
jobs.push({
  id: "D21",
  family: "D",
  index: 21,
  source: cases[12].source,
  distinct: 2,
});
jobs.push(
  ...scaleJobs,
  ...remainingBJobs,
  ...dRequests,
  ...eRequests,
  ...surdJobs,
  partitionJob,
  ...invariantJobs,
  extensionJob,
  odeJob,
  systemJob,
  dPolynomial,
  ...suitePolynomials,
  ...sumJobs,
  ...suitePrimitives,
  ...polynomialJobs,
  ...primitiveJobs,
  assumptionJob,
  ...referenceJobs,
);
const args = process.argv.slice(2);
const missing = args.includes("--missing");
const limitArg = args.find((arg) => arg.startsWith("--limit="));
const limit = limitArg ? Number(limitArg.slice(8)) : Infinity;
if (limitArg && (!Number.isSafeInteger(limit) || limit < 1))
  throw Error("Expected a positive case limit");
const indices = args.filter(
  (arg) => arg !== "--missing" && arg !== "--all" && arg !== limitArg,
);
if (args.includes("--all") && indices.length)
  throw Error("Choose --all or individual workload indices");
const selected = args.includes("--all")
  ? Object.keys(workloadFamilies)
  : indices;
const requested = (job) =>
  selected.includes(job.id) || selected.includes(job.family);
for (const [families, load] of [
  [["G"], gJobs],
  [["J"], rurJobs],
  [["A_interfaces", "A_ffi"], interfaceApplicability],
]) {
  if (
    selected.some((id) =>
      families.some(
        (f) =>
          id === f ||
          (id.startsWith(f) && /^[1-9][0-9]*$/.test(id.slice(f.length))),
      ),
    )
  )
    jobs.push(...load());
}
if (
  selected.some(
    (id) => /^[FH]([1-9][0-9]*)?$/.test(id) && !jobs.some((j) => j.id === id),
  )
) {
  const existing = new Set(jobs.map((j) => j.id));
  jobs.push(
    ...integrationInventory().filter(
      (j) => requested(j) && !existing.has(j.id),
    ),
  );
}
if (args.includes("--all")) {
  const ids = new Set(jobs.map((j) => j.id));
  for (const [family, count] of Object.entries(workloadFamilies))
    for (let index = 1; index <= count; index++)
      if (!ids.has(family + index))
        throw Error("Missing request adapter for " + family + index);
  if (ids.size !== jobs.length) throw Error("Duplicate workload index");
}
if (selected.some((id) => !jobs.some((c) => c.id === id || c.family === id)))
  throw Error("Unknown workload index");
async function execute(request) {
  const start = performance.now(),
    attempts = [],
    intermediate = [];
  const child = fork(
    fileURLToPath(new URL("./worker.mjs", import.meta.url)),
    [],
    { stdio: ["ignore", "ignore", "inherit", "ipc"] },
  );
  return new Promise((resolve, reject) => {
    let provisional,
      response,
      expired = false;
    const timer = setTimeout(() => {
      expired = true;
      child.kill("SIGKILL");
    }, budgetMs);
    child.on("message", (m) => {
      if (m.attempt) attempts.push(m.attempt);
      if (m.intermediate) intermediate.push(m.intermediate);
      if (m.result) response = m.result;
      if (m.provisional) provisional = m.provisional;
    });
    child.once("error", (error) => {
      clearTimeout(timer);
      reject(error);
    });
    child.once("exit", (code, signal) => {
      clearTimeout(timer);
      let result = expired
        ? { outcome: "timeout", benchmarkVerdict: "timeout" }
        : (response ?? {
            outcome: "error",
            benchmarkVerdict: "error",
            error: "worker exited " + (signal ?? code),
          });
      if (
        provisional &&
        (result.outcome === "timeout" || result.outcome === "error")
      ) {
        const failed = { ...result, stage: "fallback" };
        if (attempts.length > 1) intermediate[attempts.length - 1] = failed;
        result = { ...provisional, fallbackFailure: failed };
      }
      resolve({
        attempts,
        intermediate,
        elapsedMs: Math.round(performance.now() - start),
        ...result,
      });
    });
    child.send(request);
  });
}
const refreshedCoverage = new Set();
let measured = 0;
for (const c of jobs) {
  if (selected.length && !requested(c)) continue;
  const pending = modes.filter(
    (mode) =>
      !missing ||
      !rows.some(
        (row) =>
          row.pin === pin &&
          row.mode === mode &&
          row.family === c.family &&
          row.index === c.index &&
          row.budgetMs === budgetMs,
      ),
  );
  if (!pending.length) continue;
  if (measured >= limit) break;
  measured++;
  const conversionError =
    c.conversionError ??
    (c.variable && c.variable !== "x"
      ? "Unsupported bound variable " + c.variable
      : undefined);
  const verify =
    !conversionError &&
    (["F", "H"].includes(c.family) ||
      suitePrimitives.includes(c) ||
      sumJobs.includes(c) ||
      invariantJobs.includes(c) ||
      c === odeJob)
      ? referenceSetup(c)
      : (result) => result;
  for (const mode of pending) {
    const request = {
      mode,
      source: c.source,
      budgetMs,
      distinct: c.distinct,
      points: c.points,
      operation: c.operation,
      parameters: c.parameters,
      family: c.family,
    };
    const result = conversionError
      ? {
          attempts: [],
          intermediate: [],
          outcome: "unsupported",
          benchmarkVerdict: "unavailable",
          reason: conversionError,
          stage: "input-adapter",
        }
      : verify(await execute(request));
    if (c.operation === "b_algebra" && result.outcome === "answer") {
      result.benchmarkVerdict = judgeBOperation(c, result.value);
      result.benchmarkEvidence = {
        verifier: "pinned B sample and term-count criteria",
        source: c.original,
      };
    }
    if (result.trace)
      result.trace = await withRoute(
        result.trace,
        result.attempts,
        result.intermediate,
        result.selectedAttempt,
      );
    if (c.operation === "coverage_probe") refreshedCoverage.add(c.id);
    const row = {
      pin,
      family: c.family,
      index: c.index,
      mode,
      input: c.source,
      fixture: c.fixture,
      parameters: c.parameters,
      ...(c.upstreamBudgetSeconds && {
        upstreamBudgetSeconds: c.upstreamBudgetSeconds,
      }),
      budgetMs,
      node: process.version,
      cpu: cpus()[0].model,
      platform: process.platform,
      arch: process.arch,
      ...result,
    };
    const old = rows.findIndex(
      (r) => r.family === c.family && r.index === c.index && r.mode === mode,
    );
    if (old < 0) rows.push(row);
    else rows[old] = row;
    rows.sort(
      (a, b) =>
        a.family.localeCompare(b.family) ||
        a.index - b.index ||
        modes.indexOf(a.mode) - modes.indexOf(b.mode),
    );
    writeFileSync(
      path + ".new",
      rows.map((r) => JSON.stringify(r)).join("\n") + "\n",
    );
    renameSync(path + ".new", path);
    writeFileSync(new URL("./SCOREBOARD.md", import.meta.url), render(rows));
    console.log(
      c.id,
      mode,
      result.outcome,
      result.trace?.summary.status ?? "",
      row.elapsedMs ?? row.stage,
    );
  }
}

const needsOracle = (r) =>
  refreshedCoverage.has(r.family + r.index) ||
  (!r.benchmarkEvidence &&
    (!selected.length ||
      selected.includes(r.family) ||
      selected.includes(r.family + r.index)));
if (
  rows.some(
    (r) =>
      r.outcome === "answer" &&
      (r.family === "J" ||
        [...dRequests, ...eRequests].some(
          (j) => j.id === r.family + r.index,
        )) &&
      needsOracle(r),
  )
) {
  verifyCoverage(rows, needsOracle);
  writeFileSync(
    path + ".new",
    rows.map((r) => JSON.stringify(r)).join("\n") + "\n",
  );
  renameSync(path + ".new", path);
  writeFileSync(new URL("./SCOREBOARD.md", import.meta.url), render(rows));
}
