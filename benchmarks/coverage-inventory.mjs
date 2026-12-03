// Read case constructors, in execution order, from the pinned Git objects.
import { execFileSync } from "node:child_process";
import { readFileSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import assert from "node:assert/strict";
import { pin, families, modes } from "./workload.mjs";
const file = new URL("./results/coverage-inventory.json", import.meta.url);
const domains = {
  "Polynomial algebra": [
    "factor",
    "partfrac",
    "gcd",
    "resultant",
    "discriminant",
    "groebner",
    "cfactor",
  ],
  Equations: ["solve", "diophantine"],
  Transforms: ["laplace", "ilaplace", "ztrans"],
  "Calculus and differential equations": [
    "desolve_ivp",
    "limit",
    "series",
    "sum",
    "integrate",
  ],
  "Linear algebra": ["det", "eigenvals"],
  "Number theory": ["ifactor"],
  Simplification: ["assume_simplify", "trigsimp"],
};
export function coverageInventory(checkout) {
  if (!checkout)
    throw Error("Set BENCHMARK_CHECKOUT to the pinned workload checkout");
  const git = (...args) =>
    execFileSync("git", ["-C", checkout, ...args], {
      encoding: "utf8",
    }).trimEnd();
  const cases = [],
    blobs = {};
  for (const [family, path] of [
    ["D", "D_coverage/problems.jl"],
    ["E", "E_suite/problems.jl"],
  ]) {
    const gitPath = pin + ":" + path,
      code = git("show", gitPath);
    blobs[family] = { path, object: git("rev-parse", gitPath) };
    const categories =
      family === "E"
        ? JSON.parse(code.match(/^const CAT = (\[[\s\S]*?\])/m)[1])
        : [];
    const declarations =
      family === "D"
        ? code.matchAll(/^    P\(("(?:\\.|[^"\\])*"), :(\w+),/gm)
        : code.matchAll(/^    P\(CAT\[(\d+)\], ("(?:\\.|[^"\\])*"),/gm);
    let index = 0;
    for (const [, a, b] of declarations) {
      index++;
      const name = JSON.parse(family === "D" ? a : b);
      const domain =
        family === "D"
          ? Object.keys(domains).find((d) => domains[d].includes(b))
          : categories[Number(a) - 1];
      if (!domain) throw Error("Unknown domain for " + family + index);
      cases.push({
        id: family + index,
        family,
        index,
        name,
        domain,
        ...(family === "D" ? { operation: b } : {}),
      });
    }
    assert.equal(
      index,
      families[family],
      "Incomplete list of " + family + " declarations",
    );
  }
  return { pin, blobs, cases };
}
if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const flag = process.argv[2];
  if (flag === "--write" || flag === "--verify") {
    const expected = coverageInventory(process.env.BENCHMARK_CHECKOUT);
    if (flag === "--write")
      writeFileSync(file, JSON.stringify(expected, null, 2) + "\n");
    else assert.deepEqual(JSON.parse(readFileSync(file, "utf8")), expected);
    console.log(expected.cases.length + " pinned D/E entries");
  } else {
    const catalog = JSON.parse(readFileSync(file, "utf8"));
    const rows = readFileSync(
      new URL("./results/comparison.jsonl", import.meta.url),
      "utf8",
    )
      .trimEnd()
      .split("\n")
      .filter(Boolean)
      .map(JSON.parse);
    const seen = new Set(
      rows
        .filter((r) => r.pin === pin)
        .map((r) => r.family + r.index + "/" + r.mode),
    );
    const selected = process.argv.slice(2);
    if (selected.some((f) => !["D", "E"].includes(f)))
      throw Error("Expected D or E");
    for (const c of catalog.cases.filter(
      (c) => !selected.length || selected.includes(c.family),
    )) {
      const missing = modes.filter((m) => !seen.has(c.id + "/" + m));
      if (missing.length)
        console.log([c.id, c.domain, c.name, missing.join(",")].join("\t"));
    }
  }
}
