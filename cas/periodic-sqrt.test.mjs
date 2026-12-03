import { test } from "node:test";
import assert from "node:assert/strict";
import { solveSurd, checkSurd } from "./periodic-sqrt.ts";
test("Pell pairs and square-root periods replay as separate claims", async () => {
  for (const radicand of [2, 3, 13, 61, 109]) {
    for (const operation of ["pell_solution", "periodic_sqrt"]) {
      const p = { operation, radicand },
        r = await solveSurd(p),
        receipt = r.trace.context.received[0];
      assert.equal(r.trace.summary.status, "valid");
      if (operation === "pell_solution") {
        const v = r.value;
        if (radicand === 61)
          assert.deepEqual(v, { x: "1766319049", y: "226153980" });
        assert.equal(
          (await checkSurd(p, { x: v.x, y: "0" }, receipt)).trace.summary
            .status,
          "refuted",
        );
      } else {
        const v = r.value;
        if (radicand === 61)
          assert.deepEqual(v.period, [1, 4, 3, 1, 2, 2, 1, 3, 4, 1, 14]);
        assert.equal(
          (
            await checkSurd(
              p,
              { ...v, period: [v.period[0] + 1, ...v.period.slice(1)] },
              receipt,
            )
          ).trace.summary.status,
          "refuted",
        );
        assert.equal(
          (await checkSurd(p, { prefix: [v.head, ...v.period] }, receipt)).trace
            .summary.status,
          "incomplete",
        );
      }
    }
  }
  await assert.rejects(
    solveSurd({ operation: "periodic_sqrt", radicand: 9 }),
    RangeError,
  );
});
