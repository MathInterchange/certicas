import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { join } from "node:path";
import { families, pin } from "./scoreboard.mjs";
import { translate } from "./primitives.mjs";

export function integrationInventory(
  checkout = process.env.BENCHMARK_CHECKOUT,
) {
  if (!checkout)
    throw Error(
      "Set BENCHMARK_CHECKOUT to a local checkout of the pinned workloads",
    );
  const stdout = execFileSync(
    process.env.JULIA_BIN ?? "julia",
    [
      "--startup-file=no",
      "--project=" + join(checkout, "envs/subprocess"),
      fileURLToPath(new URL("./integration-inventory.jl", import.meta.url)),
      checkout,
      pin,
    ],
    { encoding: "utf8", timeout: 120000, maxBuffer: 16 * 1024 * 1024 },
  );
  const rows = stdout.trimEnd().split("\n").map(JSON.parse);
  for (const family of ["F", "H"]) {
    const batch = rows.filter((r) => r.family === family);
    if (
      batch.length !== families[family] ||
      batch.some((r, i) => r.index !== i + 1)
    )
      throw Error("Incomplete inventory for family " + family);
  }
  const params = new Set(
    "a b c d e f g h m n p q r s t k j i A B C D F".split(" "),
  );
  return rows.map((row) => {
    const source = translate(row.source),
      symbols = new Set(),
      ops = new Set();
    let symbolicPower = false,
      fractionalPower = false;
    function visit(f) {
      if (typeof f === "string") {
        if (params.has(f) && f !== row.variable) symbols.add(f);
        return;
      }
      if (!Array.isArray(f)) return;
      const [op, ...args] = f;
      ops.add(op);
      if (op === "Power") {
        if (
          params.has(args[1]) ||
          (Array.isArray(args[1]) &&
            args[1].flat(Infinity).some((v) => params.has(v)))
        )
          symbolicPower = true;
        if (
          (typeof args[1] === "number" && !Number.isInteger(args[1])) ||
          (Array.isArray(args[1]) &&
            args[1][0] === "Divide" &&
            args[1].slice(1).every(Number.isInteger) &&
            args[1][1] % args[1][2] !== 0)
        )
          fractionalPower = true;
      }
      args.forEach(visit);
    }
    visit(source);
    return {
      ...row,
      fixture: {
        original: row.original,
        variable: row.variable,
        rule: row.rule,
        mathjson: row.source,
        conversionError: row.conversionError,
        translator: row.translator,
        pinnedConversionError: row.pinnedConversionError,
        sampleConditions: row.sampleConditions,
        sampleParameters: row.sampleParameters,
      },
      id: row.family + row.index,
      operation: "integrate",
      source,
      parameters: [...symbols].sort(),
      operations: [...ops].sort(),
      symbolicPower,
      fractionalPower,
    };
  });
}
export function inventorySummary(jobs) {
  const frequencies = new Map();
  const record = (feature, family) => {
    const counts = frequencies.get(feature) ?? { F: 0, H: 0 };
    counts[family]++;
    frequencies.set(feature, counts);
  };
  for (const j of jobs) {
    record("All executable inputs", j.family);
    if (j.conversionError) {
      record("No pinned MathJSON translation", j.family);
      continue;
    }
    record("Translated", j.family);
    if (j.translator) record("Extended input adapter", j.family);
    if (j.parameters.length) record("Free parameters", j.family);
    if (j.symbolicPower) record("Parameter in exponent", j.family);
    if (j.fractionalPower || j.operations.includes("Sqrt"))
      record("Radical or explicit fractional power", j.family);
    for (const [label, heads] of [
      ["Trigonometric", ["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"]],
      ["Logarithmic", ["Ln"]],
      ["Exponential", ["Exp"]],
      ["Hyperbolic", ["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"]],
    ])
      if (j.operations.some((h) => heads.includes(h))) record(label, j.family);
  }
  return Object.fromEntries(
    [...frequencies].sort(([, a], [, b]) => b.F + b.H - (a.F + a.H)),
  );
}
if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const jobs = integrationInventory();
  console.log(
    JSON.stringify({ pin, features: inventorySummary(jobs) }, null, 2),
  );
}
