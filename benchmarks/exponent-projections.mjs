// Diagnostic for the old unsupported cohort. Leave parameter declarations intact
// and replace only a named exponent with the fixture's exact small integer.
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
const checkout = resolve(process.argv[2] ?? ".");
const local = (f) => pathToFileURL(resolve(checkout, f));
const { Unsupported } = await import(
  local("prototypes/guided-integration/expressions.ts")
);
const { integrate } = await import(local("cas/integrate.ts"));
const { unsupportedClasses } = await import(
  local("benchmarks/integration-priorities.mjs")
);
const rows = readFileSync(local("benchmarks/results/comparison.jsonl"), "utf8")
  .trimEnd()
  .split("\n")
  .map(JSON.parse);
const cases = new Map();
for (const { group, ids } of unsupportedClasses(rows)) {
  for (const id of ids)
    if (
      group === "Parameter powers" ||
      (group === "Exponential or logarithmic" && id.startsWith("H"))
    )
      cases.set(id, group);
}
const hasX = (f) => f === "x" || (Array.isArray(f) && f.slice(1).some(hasX));
console.log(
  "baseline_group\tcase\treplaced_exponents\tprojected_kernel_result",
);
for (const r of rows) {
  const id = r.family + r.index;
  if (r.mode !== "kernel" || !cases.has(id)) continue;
  const replacements = new Set();
  function project(f) {
    if (!Array.isArray(f)) return f;
    const [op, ...args] = f;
    if (
      op === "Power" &&
      hasX(args[0]) &&
      typeof args[1] === "string" &&
      args[1] !== "x"
    ) {
      const k = r.fixture.sampleParameters?.[args[1]];
      if (Number.isSafeInteger(k) && Math.abs(k) <= 16) {
        replacements.add(args[1] + "=" + k);
        if (k === 0) return 1;
        if (k === 1) return project(args[0]);
        return [op, project(args[0]), k];
      }
    }
    return [op, ...args.map(project)];
  }
  const input = project(r.input);
  let result = "no named integer specialization";
  if (replacements.size) {
    try {
      const answer = await integrate(input, { parameters: r.parameters });
      result =
        answer.trace.summary.status === "valid"
          ? "conditional primitive"
          : "unchecked";
    } catch (error) {
      if (!(error instanceof RangeError) && !(error instanceof Unsupported))
        throw error;
      result = "unsupported";
    }
  }
  console.log(
    [cases.get(id), id, [...replacements].join(",") || "-", result].join("\t"),
  );
}
