import test from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { createRequire } from "node:module";
import { gunzipSync, gzipSync } from "node:zlib";
import { scaleJobs, evaluateScale, replayScale } from "./i-scale.mjs";

function factory() {
  const require = createRequire(
    new URL(
      "../prototypes/polynomial-factorization/package.json",
      import.meta.url,
    ),
  );
  const { ComputeEngine } = require("@cortex-js/compute-engine");
  return { engine: new ComputeEngine(), version: ComputeEngine.version };
}
const run = (n, mode = "kernel", record = () => {}) =>
  evaluateScale(
    { source: scaleJobs[n - 1].source, mode, budgetMs: 120000 },
    factory,
    record,
  );
const raw = (r) => JSON.parse(r.trace.steps[0].proposal.raw.text);
const decode = (raw) =>
  JSON.parse(gunzipSync(Buffer.from(raw.archive.data, "base64")));
function replace(input, value) {
  const bytes = Buffer.from(JSON.stringify(value));
  return {
    ...input,
    archive: {
      ...input.archive,
      length: bytes.length,
      sha256: createHash("sha256").update(bytes).digest("hex"),
      data: gzipSync(bytes).toString("base64"),
    },
  };
}

test("all pinned inputs, including the full 100000-leaf trees and all compiled calls", async () => {
  for (const { index, source } of scaleJobs) {
    const r = await run(index);
    assert.equal(r.benchmarkVerdict, "verified", "I" + index);
    assert.equal(r.trace.steps[0].assessment.status, "proven", "I" + index);
    if (source.op === "expand")
      assert.equal(r.value.terms, [165, 969, 2925, 6545][index - 1]);
    if (source.op === "codegen") {
      const v = decode(raw(r));
      assert.equal(v.values.length, 1000);
      assert.ok(v.elapsedSeconds >= 0);
    }
    if (index === 9) {
      assert.equal(source.tree.nodes, 224854);
      assert.equal(
        source.tree.sha256,
        "c9b5ac186dbccf1475d660365d11e311354e8692967c972982036e2dc8f00a3b",
      );
    }
    const replay = await replayScale(
      source,
      raw(r),
      r.trace.context.received[0],
    );
    assert.deepEqual(replay.trace, r.trace);
    assert.equal(replay.benchmarkVerdict, r.benchmarkVerdict);
  }
});

test("replay checks complete coefficient support and source binding", async () => {
  const r = await run(1),
    stored = raw(r),
    source = scaleJobs[0].source,
    receipt = r.trace.context.received[0],
    polynomial = decode(stored);
  const wrong = structuredClone(polynomial);
  wrong[2] = wrong[1];
  const res = await replayScale(source, replace(stored, wrong), receipt);
  assert.equal(res.trace.steps[0].assessment.status, "unchecked");
  assert.equal(
    res.trace.steps[0].assessment.remaining[0].id,
    "multinomial_coefficients_and_full_support",
  );
  await assert.rejects(
    replayScale(
      { ...source, expression: ["Power", ["Add", "x", "y"], 8] },
      stored,
      receipt,
    ),
    /Unknown pinned/,
  );
  await assert.rejects(
    replayScale(
      source,
      { ...stored, archive: { ...stored.archive, sha256: "0".repeat(64) } },
      receipt,
    ),
    /Corrupt/,
  );
});

test("sampling cannot certify an incorrect symbolic substitution", async () => {
  const r = await run(7),
    stored = raw(r),
    source = scaleJobs[6].source,
    receipt = r.trace.context.received[0];
  const v = await replayScale(
    source,
    replace(stored, ["Add", decode(stored), ["Subtract", "x", 0.37]]),
    receipt,
  );
  assert.equal(v.benchmarkVerdict, "verified");
  assert.equal(v.trace.steps[0].assessment.status, "unchecked");
});

test("complete native proofs stop before starting a fallback", async () => {
  for (const index of [1, 5, 10]) {
    const attempts = [],
      r = await run(index, "kernel-with-fallback", (a) =>
        attempts.push(a.engine),
      );
    assert.equal(r.trace.summary.status, "valid");
    assert.deepEqual(attempts, ["checked-cas"]);
  }
});
test("Compute Engine executes the actual dense expansion and compiles the seeded tree for all points", async () => {
  for (const n of [1, 13]) {
    const r = await run(n, "compute-engine");
    assert.equal(r.benchmarkVerdict, "verified");
    assert.equal(
      r.trace.steps[0].assessment.status,
      n === 1 ? "proven" : "unchecked",
    );
  }
});
test("compiled receipts check unsampled calls and operand order", async () => {
  const r = await run(13),
    source = scaleJobs[12].source,
    stored = raw(r),
    receipt = r.trace.context.received[0];
  assert.equal(r.trace.steps[0].assessment.status, "proven");
  const v = decode(stored);
  v.values[42] += 1;
  const wrong = await replayScale(source, replace(stored, v), receipt);
  assert.equal(wrong.benchmarkVerdict, "verified");
  assert.equal(wrong.trace.steps[0].assessment.status, "refuted");
  const changed = decode(stored);
  changed.bytecode.program[changed.bytecode.program.indexOf(2)] = 1;
  assert.equal(
    (await replayScale(source, replace(stored, changed), receipt)).trace
      .steps[0].assessment.status,
    "unchecked",
  );
});
