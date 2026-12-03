import { execFileSync } from "node:child_process";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import test from "node:test";

test("the stored Katsura10 separator restricts to one on the exact even quotient", () => {
  const local = (path) => new URL(path, import.meta.url);
  const archived = JSON.parse(
    readFileSync(local("./results/g35-intersection.json")),
  );
  const fresh = JSON.parse(
    execFileSync(
      process.execPath,
      ["benchmarks/katsura-parity.mjs", "--projector"],
      {
        cwd: local("../"),
        timeout: 120000,
        encoding: "utf8",
      },
    ),
  );
  assert.equal(fresh.projector.identity, "NF(h det(M)) = 1");
  assert.deepEqual(fresh.projector.inverse, archived.projector.inverse);
  assert.equal(fresh.projector.dimension, 32);
  assert.ok(fresh.projector.peakBits <= 2048);
});
