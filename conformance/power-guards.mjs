// Shared replay against the verification report selected by the OSR owner.
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { compileProfile } from "./normalize.mts";

const checkout = process.argv[2];
if (!checkout)
  throw Error("Pass a local OpenSymbolicRules/Verification checkout");
const revision = "766357d78b45984ebf028f08a2d2b83eef11f1ec";
const digest =
  "572c4db97649ecb7d4f69b37fd34d09bd4dc428fba68b5f01b54cf18932fe7a2";
function load(file) {
  return JSON.parse(
    execFileSync(
      "git",
      ["-C", checkout, "show", revision + ":reports/" + digest + "/" + file],
      { maxBuffer: 80 * 1024 * 1024 },
    ),
  );
}
const catalog = load("integration.osr.json");
const suite = load("conformance/integration.cases.json");
const id = "integration.power";
const rule = catalog.rules.find((r) => r.id === id);
assert.equal(catalog.build.source_digest, "sha256:" + digest);
assert.equal(suite.source_digest, catalog.build.source_digest);
assert.equal(suite.semantics.domain, "real");
assert.deepEqual(rule.conditions, [
  {
    kind: "OMA",
    applicant: { kind: "OMS", cd: "relation1", name: "neq" },
    arguments: [
      { kind: "OMV", name: "m" },
      { kind: "OMI", integer: -1 },
    ],
  },
]);
for (const domain of ["real", "complex"]) {
  const record = rule.verification.find((r) => r.domain === domain);
  assert.equal(record.source_digest, suite.source_digest);
  assert.equal(record.status, "proved");
  assert.equal(record.certified, true);
  assert.equal(record.mapping_assurance, "reviewed");
}
const run = compileProfile(catalog, "default", suite.semantics.domain);
const cases = new Map(suite.cases.map((c) => [c.id, c]));
function replay(label, input) {
  const result = run(input, suite.semantics.fuel);
  console.log(
    JSON.stringify({
      revision,
      sourceDigest: suite.source_digest,
      domain: "real",
      profile: "default",
      case: label,
      input,
      ...result,
    }),
  );
  return result;
}
for (const [label, expectedTrace] of [
  ["default/pattern.integration.power", []],
  ["default/decided.power_cubic", [id]],
  ["default/decided.power_minus_two", [id]],
]) {
  const c = cases.get(label);
  const r = replay(label, c.input);
  assert.deepEqual(r, { result: c.expected, trace: c.trace, normal: c.normal });
  assert.deepEqual(r.trace, expectedTrace);
}
const minusOne = structuredClone(
  cases.get("default/decided.power_cubic").input,
);
minusOne.arguments[0].object.arguments[1] = { kind: "OMI", integer: -1 };
assert.ok(!replay("local/power_minus_one", minusOne).trace.includes(id));
