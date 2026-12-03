// Exclusive structural inventory; consume the archived workload snapshot on stdin.
import { readFileSync } from "node:fs";
import {
  affineWaveAngles,
  unsupportedClasses,
  degreeInX,
  constantExponent,
} from "./integration-priorities.mjs";
const waves = new Set(["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"]);
const contains = (f, p) =>
  p(f) || (Array.isArray(f) && f.slice(1).some((v) => contains(v, p)));
function classify(f, x) {
  const dep = (v) => contains(v, (a) => a === x);
  const isWave = (v) => Array.isArray(v) && waves.has(v[0]) && dep(v[1]);
  const form = (v, h) => Array.isArray(v) && v[0] === h;
  const phases = [];
  function collect(v) {
    if (isWave(v)) phases.push(v[1]);
    if (Array.isArray(v)) v.slice(1).forEach(collect);
  }
  collect(f);
  if (contains(f, (v) => form(v, "Ln") && dep(v)))
    return "Logarithm in the phase or amplitude";
  if (contains(f, (v) => Array.isArray(v) && v[0].startsWith("Arc") && dep(v)))
    return "Inverse function composed with a wave";
  if (phases.some((a) => degreeInX(a, x) > 1)) return "Non-affine phase";
  if (new Set(phases.map((v) => JSON.stringify(v))).size > 1)
    return "Distinct affine phases";
  if (
    contains(
      f,
      (v) =>
        (form(v, "Exp") && dep(v)) ||
        (form(v, "Power") && !dep(v[1]) && dep(v[2])),
    )
  )
    return "Exponential weight";
  const outside = (v) =>
    v === x || (Array.isArray(v) && !isWave(v) && v.slice(1).some(outside));
  if (outside(f)) {
    if (
      contains(
        f,
        (v) =>
          form(v, "Power") &&
          dep(v[1]) &&
          !contains(v[1], isWave) &&
          !constantExponent(v[2]),
      )
    )
      return "External algebraic weight of symbolic degree";
    if (
      contains(
        f,
        (v) =>
          (form(v, "Divide") && outside(v[2])) ||
          (form(v, "Power") &&
            outside(v[1]) &&
            !contains(v[1], isWave) &&
            (constantExponent(v[2])?.[0] ?? 0n) < 0n),
      )
    )
      return "External rational weight with a denominator";
    return "External polynomial weight";
  }
  if (
    contains(f, (v) => form(v, "Power") && dep(v[1]) && !constantExponent(v[2]))
  )
    return "Symbolic power of a wave expression";
  if (
    contains(f, (v) => {
      if (form(v, "Sqrt") && dep(v)) return true;
      if (!form(v, "Power") || !dep(v[1])) return false;
      const k = constantExponent(v[2]);
      return k && k[0] % k[1] !== 0n;
    })
  )
    return "Algebraic radical in a wave expression";
  return "Other composition";
}
export function circularStructures(rows) {
  const ids = new Set(
      unsupportedClasses(rows).find((v) => v.group === "Circular trigonometric")
        ?.ids ?? [],
    ),
    groups = new Map();
  for (const r of rows) {
    const id = r.family + r.index,
      x = r.fixture?.variable ?? "x";
    if (
      r.mode !== "kernel" ||
      !ids.has(id) ||
      affineWaveAngles(r.input, x, "Circular trigonometric").size
    )
      continue;
    const group = classify(r.input, x),
      entry = groups.get(group) ?? { group, F: 0, H: 0, ids: [] };
    entry[r.family]++;
    entry.ids.push(id);
    groups.set(group, entry);
  }
  return [...groups.values()].sort(
    (a, b) => b.ids.length - a.ids.length || a.group.localeCompare(b.group),
  );
}
import { pathToFileURL } from "node:url";
if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url)
  for (const g of circularStructures(
    readFileSync(0, "utf8")
      .trimEnd()
      .split("\n")
      .map((s) => JSON.parse(s)),
  ))
    console.log([g.group, g.F, g.H, g.ids.join(" ")].join("\t"));
