import { test } from "node:test";
import assert from "node:assert/strict";
import {
  partitionCount,
  partitions,
  checkPartitionCount,
} from "./partitions.ts";
test("unordered partitions have independent pentagonal and coefficient checks", async () => {
  for (const [n, count] of [
    [0, "1"],
    [5, "7"],
    [12, "77"],
    [200, "3972999029388"],
    [500, "2300165032574323995027"],
  ]) {
    const r = await partitions(n);
    assert.equal(r.value, count);
    assert.equal(r.trace.summary.status, "valid");
    const wrong = await checkPartitionCount(
      n,
      String(BigInt(count) + 1n),
      r.trace.context.received[0],
    );
    assert.equal(wrong.trace.summary.status, "refuted");
  }
  for (const n of [-1, 1.5, 2049])
    assert.throws(() => partitionCount(n), RangeError);
});
