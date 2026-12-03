import { split } from "./dist/factor.js";
const n = BigInt(process.argv[2]),
  t = performance.now(),
  value = await split(n);
console.log(
  JSON.stringify({ n: String(n), ms: performance.now() - t, value }, (_, v) =>
    typeof v === "bigint" ? String(v) : v,
  ),
);
