import { rurJobs } from "./interface-rur.mjs";
import { ordinaryDifferentialEquation } from "../cas/checked-request.mjs";
import { classicalPde } from "../cas/classical-pde.ts";
import { judgeEJacobian } from "./e-recipes.mjs";
// Replay the original D/E case.check on the returned MathJSON without rerunning
// the engines. TOML carries typed data; the verifier never evaluates source text.
import { execFileSync } from "node:child_process";
import { readFileSync, writeFileSync, renameSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { join } from "node:path";
import { pin, render } from "./scoreboard.mjs";
import { dRequests } from "./d-requests.mjs";
import { eRequests } from "./e-requests.mjs";
const jobs = new Map([...dRequests, ...eRequests].map((j) => [j.id, j]));
function toml(v) {
  if (v == null) return "{missing_value=true}";
  if (Array.isArray(v)) return "[" + v.map(toml).join(",") + "]";
  if (typeof v === "object")
    return (
      "{" +
      Object.entries(v)
        .map(([k, val]) => JSON.stringify(k) + "=" + toml(val))
        .join(",") +
      "}"
    );
  return JSON.stringify(v);
}
export function verifyCoverage(rows, filter) {
  const selected = rows.filter(
    (r) =>
      r.outcome === "answer" &&
      (r.family === "J" || jobs.has(r.family + r.index)) &&
      (!filter || filter(r)),
  );
  if (!selected.length) return;
  const checkout = process.env.BENCHMARK_CHECKOUT,
    julia = process.env.JULIA_BIN ?? "julia";
  if (!checkout)
    throw Error("Set BENCHMARK_CHECKOUT to run the pinned D/E verifier");
  execFileSync("git", [
    "-C",
    checkout,
    "diff",
    "--quiet",
    pin,
    "--",
    "envs/subprocess/Project.toml",
    "envs/subprocess/Manifest.toml",
  ]);
  const version = execFileSync(julia, ["--version"], {
    encoding: "utf8",
  }).trim();
  if (selected.some((r) => r.family === "J"))
    for (const job of rurJobs(checkout)) jobs.set(job.id, job);
  for (const family of ["D", "E", "J"]) {
    const batch = selected.filter((r) => r.family === family);
    for (const r of batch.filter(
      (r) => r.input.recipe?.kind === "brusselator_jacobian",
    )) {
      r.benchmarkVerdict = judgeEJacobian(r.input, r.value);
      r.benchmarkEvidence = {
        verifier: "pinned Brusselator sample and checksum criteria",
        source: jobs.get(family + r.index).original,
      };
    }
    const group = batch.filter(
      (r) => r.input.recipe?.kind !== "brusselator_jacobian",
    );
    if (!group.length) continue;
    const input = group
      .map((row) => {
        const solver =
          classicalPde(row.input) ?? ordinaryDifferentialEquation(row.input);
        const residuals = solver?.post(row.value);
        const lines = [
          "[[rows]]",
          "index=" + row.index,
          "title=" + toml(jobs.get(family + row.index).original),
          "value=" + toml(row.value),
        ];
        if (residuals) lines.push("post=" + toml(residuals));
        return lines.join("\n") + "\n";
      })
      .join("\n");
    const result = execFileSync(
      julia,
      [
        "--startup-file=no",
        "--project=" + join(checkout, "envs/subprocess"),
        fileURLToPath(new URL("./coverage-oracle.jl", import.meta.url)),
        checkout,
        pin,
        family,
      ],
      { input, encoding: "utf8", maxBuffer: 32 * 1024 * 1024, timeout: 300000 },
    );
    const answers = result.trim().split("\n");
    if (answers.length !== group.length)
      throw Error("Coverage verifier response count mismatch");
    group.forEach((r, i) => {
      const [index, status, note] = answers[i].split("\t");
      if (
        Number(index) !== r.index ||
        ![
          "verified",
          "verified_numeric",
          "wrong",
          "unverified",
          "unsolved",
        ].includes(status)
      )
        throw Error("Unexpected coverage verifier response");
      r.benchmarkVerdict = status;
      r.benchmarkEvidence = {
        verifier: family + " pinned case.check",
        version,
        source: jobs.get(family + r.index).original,
        note: Buffer.from(note ?? "", "base64").toString(),
      };
    });
  }
}
if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const path = fileURLToPath(
    new URL("./results/comparison.jsonl", import.meta.url),
  );
  const rows = readFileSync(path, "utf8").trim().split("\n").map(JSON.parse);
  verifyCoverage(rows);
  writeFileSync(
    path + ".new",
    rows.map((r) => JSON.stringify(r)).join("\n") + "\n",
  );
  renameSync(path + ".new", path);
  writeFileSync(new URL("./SCOREBOARD.md", import.meta.url), render(rows));
}
