// The suites are consumed by immutable Git object ID. No network is used.
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import { isDeepStrictEqual } from "node:util";
import { compileProfile } from "./normalize.mts";
const [checkout, ...requested] = process.argv.slice(2);
if (!checkout)
  throw Error("Pass the local OpenSymbolicRules/Conformance checkout");
const suites = ["algebra", "trigonometry", "logic", "calculus", "integration"];
const revision = "70349efee31237dc38f923e357616ccd33c489e1";
for (const area of requested.length ? requested : suites) {
  if (!suites.includes(area)) throw Error("Unknown suite");
  const files = {};
  function load(suffix) {
    const path = "suites/" + area + "/" + area + "." + suffix + ".json";
    const buffer = execFileSync(
      "git",
      ["-C", checkout, "show", revision + ":" + path],
      { maxBuffer: 80 * 1024 * 1024 },
    );
    files[suffix] = createHash("sha256").update(buffer).digest("hex");
    return JSON.parse(buffer);
  }
  const catalog = load("osr"),
    suite = load("cases");
  if (
    catalog.build.source_digest !== suite.source_digest ||
    catalog.ruleset !== area
  )
    throw Error("Inconsistent suite metadata");
  const profiles = new Map(),
    failures = [];
  for (const c of suite.cases) {
    if (!profiles.has(c.profile))
      profiles.set(
        c.profile,
        compileProfile(catalog, c.profile, suite.semantics.domain),
      );
    const r = profiles.get(c.profile)(c.input, suite.semantics.fuel);
    if (
      r.normal !== c.normal ||
      !isDeepStrictEqual(r.trace, c.trace) ||
      !isDeepStrictEqual(r.result, c.expected)
    )
      failures.push({ id: c.id, trace: r.trace, expected: c.trace });
  }
  console.log(
    JSON.stringify({
      area,
      revision,
      files,
      sourceDigest: suite.source_digest,
      cases: suite.cases.length,
      passed: suite.cases.length - failures.length,
      failures: failures.slice(0, 5),
    }),
  );
  if (failures.length) process.exitCode = 1;
}
