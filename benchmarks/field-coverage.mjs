import { parametricWaveField } from "../cas/parametric-wave-field.ts";
// Feed a saved comparison.jsonl on stdin to reproduce the pre-implementation denominator.
import { readFileSync } from "node:fs";
import {
  unsupportedClasses,
  affineWaveAngles,
} from "./integration-priorities.mjs";
import { realWaveField } from "../cas/real-wave-field.ts";
const rows = readFileSync(0, "utf8")
  .trim()
  .split("\n")
  .filter(Boolean)
  .map((s) => JSON.parse(s));
const inputs = new Map(
  rows.filter((r) => r.mode === "kernel").map((r) => [r.family + r.index, r]),
);
for (const group of unsupportedClasses(rows)) {
  if (
    ![
      "Circular trigonometric",
      "Hyperbolic",
      "Exponential or logarithmic",
    ].includes(group.group)
  )
    continue;
  const rationalSyntax = [],
    certified = [],
    overBudget = [];
  for (const id of group.ids) {
    const row = inputs.get(id);
    if (
      affineWaveAngles(row.input, row.fixture?.variable ?? "x", group.group)
        .size
    )
      rationalSyntax.push(id);
    try {
      const plan =
        row.input &&
        (realWaveField(row.input, row.parameters ?? []) ??
          parametricWaveField(row.input, row.parameters ?? []));
      if (plan && plan.assess(plan.value()).status === "proven")
        certified.push(id);
    } catch (e) {
      if (!(e instanceof RangeError)) throw e;
      overBudget.push(id);
    }
  }
  console.log(
    JSON.stringify({
      group: group.group,
      unsupported: group.ids.length,
      rationalSyntax,
      certified,
      overBudget,
    }),
  );
}
