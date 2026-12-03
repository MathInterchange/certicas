// Verify the case set without trusting any probable-prime label from the engine.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { factorNatural, split } from "./dist/factor.js";
import { ecm } from "./dist/ecm.js";
import { verifyFactors } from "./verify.mjs";
const read = (p) => JSON.parse(readFileSync(new URL(p, import.meta.url)));
assert.deepEqual((await factorNatural(1n)).factors, []);
await assert.rejects(() => factorNatural(0n), RangeError);
await assert.rejects(() => factorNatural(-1n), RangeError);
assert.equal((await split(1009n ** 5n)).method, "perfect power");
assert.equal(await split(1009n), undefined);
const ecmInput = 1009n * 1000003n,
  d = ecm(ecmInput, 200, 12);
assert(d > 1n && d < ecmInput && ecmInput % d === 0n);
for (const c of read("./cases.json").filter((x) => x.id.startsWith("C"))) {
  const n = BigInt(c.source),
    start = performance.now();
  const r = await factorNatural(n);
  assert.deepEqual(r.unresolved, []);
  verifyFactors(
    n,
    r.factors.map((x) => [x.p, x.exponent]),
  );
  console.log(
    JSON.stringify({
      id: c.id,
      ms: performance.now() - start,
      certifiedFactors: r.factors.map((x) => [String(x.p), x.exponent]),
      methods: r.splits.map((s) => s.method),
    }),
  );
}
for (const f of ["browser-cpu.jsonl", "browser-software.jsonl"]) {
  for (const line of readFileSync(new URL(f, import.meta.url), "utf8")
    .trim()
    .split("\n")) {
    const r = JSON.parse(line);
    verifyFactors(BigInt(r.n), [
      [BigInt(r.result.factor), 1],
      [BigInt(r.result.cofactor), 1],
    ]);
  }
}
