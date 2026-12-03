// Grading and trace verification have distinct scopes. Bind each F/H domain
// audit to the proof of this candidate at this pinned workload index.
import { readFileSync } from "node:fs";
const extensions = new Map(
  readFileSync(
    new URL("./results/primitive-continuations.jsonl", import.meta.url),
    "utf8",
  )
    .trim()
    .split("\n")
    .filter(Boolean)
    .map((line) => {
      const { binding, trace } = JSON.parse(line);
      const evidence = trace.steps[0].assessment.evidence;
      if (evidence.artifact.realBinding !== binding)
        throw Error("Continuation archive refers to a different real claim");
      return [binding, evidence.binding];
    }),
);
const audit = new Map(
  readFileSync(
    new URL("./results/stencil-domains.jsonl", import.meta.url),
    "utf8",
  )
    .trim()
    .split("\n")
    .filter(Boolean)
    .map((line) => {
      const row = JSON.parse(line);
      const valid =
        row.scope === "covered" &&
        (!row.continuationBinding ||
          extensions.get(row.binding) === row.continuationBinding);
      return [[row.pin, row.mode, row.case, row.binding].join("/"), valid];
    }),
);
export function coveredPass(row) {
  if (row.trace?.summary.status !== "valid") return false;
  if (!["F", "H"].includes(row.family)) return true;
  const binding = row.trace.steps?.at(-1)?.assessment?.evidence?.binding;
  return (
    audit.get(
      [row.pin, row.mode, row.family + row.index, binding].join("/"),
    ) === true
  );
}
