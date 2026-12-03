import test from "node:test";
import assert from "node:assert/strict";
import { partsBinomial } from "./parts-binomial.ts";

test("integration by parts binds the submitted log and keeps the binomial degeneration", () => {
  const x = "x";
  const f = [
    "Multiply",
    ["Power", x, "m"],
    ["Ln", ["Add", "a", ["Power", x, "n"]]],
  ];
  const job = partsBinomial(f, ["a", "m", "n"]);
  assert.ok(job);
  assert.equal(job.assess(0).status, "unchecked");
  assert.equal(job.assess(job.value()).status, "proven");
  assert.ok(
    JSON.stringify(job.value()).includes(JSON.stringify(["Equal", "a", 0])),
  );
  assert.ok(
    JSON.stringify(job.value()).includes(JSON.stringify(["Equal", "n", 0])),
  );
});
