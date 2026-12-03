// Isolated experiment. Invoke under an external wall-clock deadline.
import { registerHooks } from "node:module";
import { readFileSync } from "node:fs";
const [id, count = "80"] = process.argv.slice(2);
if (!/^G[1-9]\d*$/.test(id)) throw Error("Expected a G workload ID");
const row = readFileSync(
  new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
)
  .trimEnd()
  .split("\n")
  .map(JSON.parse)
  .find((r) => r.mode === "kernel" && r.family + r.index === id);
if (!row || row.input.characteristic)
  throw Error("Expected a rational G system");
let start,
  peakBits = 0,
  startedPairs = 0,
  last = 0;
function report(status) {
  console.log(
    JSON.stringify({
      id,
      peakBits,
      startedPairs,
      replayMs: Math.round(performance.now() - start),
      status,
    }),
  );
}
globalThis.observeReplayPair = () => {
  startedPairs++;
};
globalThis.observeReplayCoefficient = (n, d) => {
  if (start === undefined) return;
  peakBits = Math.max(
    peakBits,
    (n < 0n ? -n : n).toString(2).length,
    d.toString(2).length,
  );
  const now = performance.now();
  if (now - last > 1000) {
    last = now;
    report("running");
  }
};
registerHooks({
  load(url, ctx, next) {
    if (url !== new URL("../cas/groebner.ts", import.meta.url).href)
      return next(url, ctx);
    const source = readFileSync(new URL(url), "utf8");
    const guard =
      /if \(n > 1n << 2048n[^\n]*\n\s*throw RangeError\("Exact coefficient exceeds 2048 bits"\);/g;
    const pair = "for (const pair of raw.pairs) {";
    if (
      [...source.matchAll(guard)].length !== 1 ||
      source.split(pair).length !== 2
    )
      throw Error("Verifier changed; review profiling hooks");
    return {
      source: source
        .replace(guard, "globalThis.observeReplayCoefficient(n,d);")
        .replace(pair, pair + "globalThis.observeReplayPair();"),
      format: "module-typescript",
      shortCircuit: true,
    };
  },
});
const { modularBasisTrial } = await import("./modular-bases.mjs");
const { verifyGroebner } = await import("../cas/groebner.ts");
const reconstructed = modularBasisTrial(row.input, {
  primeLimit: Number(count),
  proposeOnly: true,
});
if (!reconstructed) throw Error("No reconstructed basis");
start = performance.now();
const check = verifyGroebner(row.input, reconstructed.proposal);
report(check.status);
