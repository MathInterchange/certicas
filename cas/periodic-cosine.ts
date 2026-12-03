import { type Formula, numberValue } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  format,
  zero,
  one,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const angles = new Map<string, Rational>([
  ["1", zero],
  ["1/2", [1n, 3n]],
  ["0", [1n, 2n]],
  ["-1/2", [2n, 3n]],
  ["-1", one],
]);
function residue([n, d]: Rational) {
  const m = 2n * d;
  return format(rational(((n % m) + m) % m, d));
}
function readFamily(f: Formula) {
  if (
    !node(f, "ImageSet", 2) ||
    !node(f[1], "Function", 2) ||
    f[2] !== "Integers"
  )
    return;
  const [, body, k] = f[1];
  if (typeof k !== "string" || !/^[a-z][a-z0-9]*$/.test(k)) return;
  const R = new SparseRing([k, "P"], "lex"),
    atoms = new Map<string, Formula>([
      [JSON.stringify(k), k],
      [JSON.stringify("Pi"), "P"],
    ]);
  const p = expand(R, renameAtoms(body, atoms));
  if (!p || p.terms.some(([[i, j]]) => i > 1 || j !== 1)) return;
  const step = p.terms.find(([[i]]) => i === 1)?.[1];
  if (!step || step[1] !== 1n || (step[0] !== 2n && step[0] !== -2n)) return;
  return residue(p.terms.find(([[i]]) => i === 0)?.[1] ?? zero);
}
export function periodicCosine(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "requiredForm"].includes(k),
    ) ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.requiredForm !== undefined &&
      source.requiredForm !== "complete periodic real solution set")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Solve", 2) || !node(cmd[1], "Equal", 2)) return;
  const x = cmd[2];
  if (
    typeof x !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(x) ||
    JSON.stringify(source.domains) !== JSON.stringify({ [x]: "real" })
  )
    return;
  const eq = cmd[1],
    cos = node(eq[1], "Cos", 1) ? eq[1] : eq[2],
    q = scalar(cos === eq[1] ? eq[2] : eq[1]);
  if (!node(cos, "Cos", 1) || cos[1] !== x || !q) return;
  const a = angles.get(format(q));
  if (!a) return;
  const reps: Rational[] = [a];
  if (a[0] !== 0n && a[0] !== a[1]) reps.push([-a[0], a[1]]);
  const k = x === "k" ? "j" : "k",
    step: Formula = ["Multiply", ["Multiply", 2, k], "Pi"];
  const images: Formula[] = reps.map((t) => [
    "ImageSet",
    [
      "Function",
      t[0] === 0n ? step : ["Add", step, ["Multiply", numberValue(t), "Pi"]],
      k,
    ],
    "Integers",
  ]);
  const value: Formula = images.length === 1 ? images[0] : ["Union", ...images],
    expected = new Set(reps.map(residue));
  function assess(v: Formula): Verdict {
    const f = translate(v),
      branches = Array.isArray(f) && f[0] === "Union" ? f.slice(1) : [f];
    const actual = new Set(branches.map(readFamily));
    if (
      actual.size !== expected.size ||
      [...actual].some((a) => typeof a !== "string" || !expected.has(a))
    )
      return {
        status: "unchecked",
        reason:
          "The submitted families leave an angle, integer parameter, or full-period coverage unresolved.",
        open: ["complete_periodic_real_set"],
      };
    return {
      status: "proven",
      reason:
        "Cosine decreases bijectively from 1 to −1 on [0,π]. Its exact value fixes the angle there. Evenness and period 2π give all real solutions. Each submitted integer image has step ±2π and the residues cover exactly the required angles.",
      artifact: {
        target: format(q!),
        angleOverPi: format(a!),
        residuesOverPi: [...expected],
        periodOverPi: 2,
        parameterDomain: "Integers",
      },
    };
  }
  return { value, assess, domains: { [x]: "real" } };
}
