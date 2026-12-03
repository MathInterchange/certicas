import { readFileSync } from "node:fs";
import { circularStructures } from "./circular-structures.mjs";
import { integrate } from "../cas/integrate.ts";
const rows = readFileSync(
  process.argv[2] ?? new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
)
  .trimEnd()
  .split("\n")
  .map(JSON.parse);
const groups = circularStructures(rows).filter((v) =>
  [
    "External algebraic weight of symbolic degree",
    "Algebraic radical in a wave expression",
  ].includes(v.group),
);
for (const { group, ids } of groups)
  for (const id of ids) {
    const row = rows.find(
      (v) => v.mode === "kernel" && v.family + v.index === id,
    );
    let anchor = "componentAnchor";
    while (row.parameters.includes(anchor)) anchor += "A";
    let trace;
    try {
      ({ trace } = await integrate(row.input, {
        componentAnchor: anchor,
        parameters: [...row.parameters, anchor],
      }));
    } catch (error) {
      if (error.message !== "No component primitive for this integrand")
        throw error;
      console.log(JSON.stringify({ id, group, status: "unsupported" }));
      continue;
    }
    console.log(
      JSON.stringify({
        id,
        group,
        scope: "declared regular segment",
        status: trace.steps[0].assessment.status,
        used: trace.summary.used,
        binding: trace.steps[0].assessment.evidence.binding,
      }),
    );
    if (trace.summary.status !== "valid") process.exitCode = 1;
  }
