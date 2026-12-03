// Group the actual unresolved F/H inputs by expression structure. This is a
// workload ranking; the original syntax, domains and assessments stay intact.
import { underdeterminedByStatement } from "./workload.mjs";
import { coveredPass } from "./stencil-coverage.mjs";
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
function depends(f, x) {
  return f === x || (Array.isArray(f) && f.slice(1).some((a) => depends(a, x)));
}
function exponent(f, x) {
  if (typeof f === "number") return String(f);
  if (
    Array.isArray(f) &&
    f[0] === "Divide" &&
    typeof f[1] === "number" &&
    typeof f[2] === "number"
  )
    return f[1] + "/" + f[2];
  return depends(f, x) ? shape(f, x) : "k";
}
function shape(f, x) {
  if (f === x) return "x";
  if (!depends(f, x)) return "c";
  const [head, ...args] = f;
  if (head === "Power")
    return "pow(" + shape(args[0], x) + "," + exponent(args[1], x) + ")";
  if (head === "Multiply" || head === "Add") {
    const items = [];
    function collect(a) {
      if (!depends(a, x)) {
        if (!items.includes("c")) items.push("c");
      } else if (Array.isArray(a) && a[0] === head) a.slice(1).forEach(collect);
      else items.push(shape(a, x));
    }
    args.forEach(collect);
    return (
      (head === "Multiply" ? "mul" : "add") + "(" + items.sort().join(",") + ")"
    );
  }
  return head + "(" + args.map((a) => shape(a, x)).join(",") + ")";
}
// Count each unsupported original input once. Only heads depending on the
// integration variable determine its class (cos(a) is a coefficient).
const inputHeads = [
  [
    "Special or unspecified functions",
    new Set([
      "Gamma",
      "HurwitzZeta",
      "PolyLog",
      "LambertW",
      "FresnelC",
      "FresnelS",
      "Erf",
      "Erfc",
      "Erfi",
      "ExpIntegralEi",
      "ExpIntegralE",
      "SinIntegral",
      "CosIntegral",
      "SinhIntegral",
      "CoshIntegral",
      "FormalDerivativeAt",
      "f",
      "g",
    ]),
  ],
  [
    "Circular trigonometric",
    new Set(["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"]),
  ],
  ["Hyperbolic", new Set(["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"])],
  [
    "Inverse circular or hyperbolic",
    new Set([
      "Arcsin",
      "Arccos",
      "Arctan",
      "Arccot",
      "Arcsec",
      "Arccsc",
      "Arcsinh",
      "Arccosh",
      "Arctanh",
      "Arccoth",
      "Arcsech",
      "Arccsch",
    ]),
  ],
  ["Exponential or logarithmic", new Set(["Exp", "Ln"])],
];
// The adapter can spell 3/2 as Divide(3,2) or Multiply(3,Power(2,-1)).
export function constantExponent(e) {
  if (Number.isSafeInteger(e)) return [BigInt(e), 1n];
  if (!Array.isArray(e)) return;
  const [op, l, r] = e,
    a = constantExponent(l);
  if (!a) return;
  if (op === "Negate" && e.length === 2) return [-a[0], a[1]];
  if (e.length !== 3) return;
  const b = constantExponent(r);
  if (!b) return;
  const [n, d] = a,
    [m, q] = b;
  if (op === "Multiply") return [n * m, d * q];
  if (op === "Divide" && m !== 0n) return [n * q, d * m];
  if (op === "Add" || op === "Subtract")
    return [n * q + (op === "Add" ? m : -m) * d, d * q];
  if (op === "Power" && m % q === 0n) {
    const power = m / q;
    if (power < -16n || power > 16n || (power <= 0n && n === 0n)) return;
    if (
      (n.toString(2).length + d.toString(2).length) *
        Number(power < 0n ? -power : power) >
      2048
    )
      return;
    return power < 0n ? [d ** -power, n ** -power] : [n ** power, d ** power];
  }
}
export function unsupportedClasses(rows) {
  const groups = new Map();
  for (const r of rows) {
    if (
      r.mode !== "kernel" ||
      r.outcome !== "unsupported" ||
      underdeterminedByStatement(r) ||
      !["F", "H"].includes(r.family)
    )
      continue;
    const heads = new Set(),
      x = r.fixture?.variable ?? "x";
    let radical = false,
      parametric = false,
      variableExponent = false;
    function inspect(f) {
      if (!Array.isArray(f) || !depends(f, x)) return;
      heads.add(f[0]);
      if (f[0] === "Power") {
        const k = constantExponent(f[2]);
        if (depends(f[2], x)) variableExponent = true;
        else if (!k) parametric = true;
        else if (k[0] % k[1] !== 0n) radical = true;
      }
      f.slice(1).forEach(inspect);
    }
    inspect(r.input);
    const group =
      inputHeads.find(([, ops]) => [...heads].some((h) => ops.has(h)))?.[0] ??
      (variableExponent
        ? "Variable exponent"
        : parametric
          ? "Parameter powers"
          : radical || heads.has("Sqrt")
            ? "Algebraic radicals"
            : [...heads].every((h) =>
                  [
                    "Multiply",
                    "Add",
                    "Subtract",
                    "Negate",
                    "Power",
                    "Divide",
                  ].includes(h),
                ) && r.input != null
              ? "Rational or polynomial"
              : "Other or untranslated");
    const counts = groups.get(group) ?? { group, F: 0, H: 0, ids: [] };
    counts[r.family]++;
    counts.ids.push(r.family + r.index);
    groups.set(group, counts);
  }
  return [...groups.values()].sort(
    (a, b) =>
      b.ids.length - a.ids.length || a.group.localeCompare(b.group, "en"),
  );
}
const circularHeads = inputHeads.find(
  ([name]) => name === "Circular trigonometric",
)[1];
const poleHeads = new Set(["Tan", "Cot", "Sec", "Csc"]);
export function degreeInX(f, x) {
  if (!depends(f, x)) return 0;
  if (f === x) return 1;
  const [op, a, b] = f;
  if (op === "Negate") return degreeInX(a, x);
  if (op === "Multiply") return degreeInX(a, x) + degreeInX(b, x);
  if (op === "Divide" && !depends(b, x)) return degreeInX(a, x);
  if (op === "Add" || op === "Subtract")
    return Math.max(degreeInX(a, x), degreeInX(b, x));
  if (op === "Power") {
    const k = constantExponent(b);
    if (k && k[0] % k[1] === 0n && k[0] / k[1] >= 0n)
      return Number(k[0] / k[1]) * degreeInX(a, x);
  }
  return Infinity;
}
export function affineWaveAngles(input, x, group) {
  const heads =
    group === "Exponential or logarithmic"
      ? new Set(["Exp"])
      : inputHeads.find(([name]) => name === group)?.[1];
  if (!heads) throw RangeError("Unknown group");
  const angles = new Set();
  function rational(v) {
    if (!depends(v, x)) return true;
    if (!Array.isArray(v)) return false;
    const [op, a, b] = v;
    if (heads.has(op)) {
      angles.add(JSON.stringify(a));
      return degreeInX(a, x) <= 1;
    }
    if (op === "Power") {
      const k = constantExponent(b);
      return !!k && k[0] % k[1] === 0n && rational(a);
    }
    return (
      ["Add", "Subtract", "Negate", "Multiply", "Divide"].includes(op) &&
      v.slice(1).every(rational)
    );
  }
  return rational(input) ? angles : new Set();
}
// Features overlap: e.g. x^m sin(x^n)^p has both a weight and a nonlinear angle.
export function circularShapes(rows) {
  const ids = new Set(
    unsupportedClasses(rows).find((g) => g.group === "Circular trigonometric")
      ?.ids ?? [],
  );
  const counts = new Map();
  for (const r of rows) {
    const id = r.family + r.index;
    if (r.mode !== "kernel" || !ids.has(id)) continue;
    const x = r.fixture?.variable ?? "x",
      tags = new Set();
    function visit(f, insideWave = false) {
      if (!Array.isArray(f) || !depends(f, x)) return;
      const [op, a, b] = f;
      if (circularHeads.has(op)) {
        if (degreeInX(a, x) > 1) tags.add("Non-affine circular argument");
        visit(a, true);
        return;
      }
      if (!insideWave && (op === "Power" || op === "Sqrt")) {
        const k = op === "Sqrt" ? [1n, 2n] : constantExponent(b);
        const baseHeads = new Set();
        function scan(v) {
          if (Array.isArray(v) && depends(v, x)) {
            baseHeads.add(v[0]);
            v.slice(1).forEach(scan);
          }
        }
        scan(a);
        if (
          [...baseHeads].some((h) => circularHeads.has(h)) &&
          (!k || k[0] % k[1] !== 0n)
        ) {
          const type = k ? "Fractional" : "General";
          tags.add(type + " power of a circular expression");
          if ([...baseHeads].some((h) => poleHeads.has(h)))
            tags.add(type + " power involving tan, cot, sec or csc");
        }
      }
      if (!insideWave && (op === "Multiply" || op === "Divide")) {
        function containsWave(v) {
          return (
            Array.isArray(v) &&
            depends(v, x) &&
            (circularHeads.has(v[0]) || v.slice(1).some(containsWave))
          );
        }
        for (const [v, other] of op === "Divide"
          ? [[a, b]]
          : [
              [a, b],
              [b, a],
            ]) {
          if (!containsWave(other)) continue;
          if (depends(v, x) && degreeInX(v, x) < Infinity)
            tags.add("Polynomial factor outside the wave");
          if (
            Array.isArray(v) &&
            (v[0] === "Exp" ||
              (v[0] === "Power" && !depends(v[1], x) && depends(v[2], x)))
          )
            tags.add("Exponential factor outside the wave");
        }
      }
      f.slice(1).forEach((v) => visit(v, insideWave));
    }
    visit(r.input);
    if (affineWaveAngles(r.input, x, "Circular trigonometric").size === 1)
      tags.add("Rational in one affine circular angle");
    if (!tags.size) tags.add("Other circular structure");
    for (const group of tags) {
      const g = counts.get(group) ?? { group, F: 0, H: 0, ids: [] };
      g[r.family]++;
      g.ids.push(id);
      counts.set(group, g);
    }
  }
  return [...counts.values()].sort(
    (a, b) =>
      b.ids.length - a.ids.length || a.group.localeCompare(b.group, "en"),
  );
}
export function rankedIntegrals(rows) {
  const groups = new Map();
  for (const r of rows) {
    if (
      r.mode !== "kernel" ||
      !["F", "H"].includes(r.family) ||
      (r.trace?.summary.status === "valid" &&
        (!["verified", "verified_numeric"].includes(r.benchmarkVerdict) ||
          coveredPass(r))) ||
      r.input == null
    )
      continue;
    const form = shape(r.input, r.fixture?.variable ?? "x");
    const g = groups.get(form) ?? {
      form,
      example: r.fixture?.original ?? form,
      F: 0,
      H: 0,
      passesUnchecked: 0,
      ids: [],
    };
    g[r.family]++;
    if (["verified", "verified_numeric"].includes(r.benchmarkVerdict))
      g.passesUnchecked++;
    g.ids.push(r.family + r.index);
    groups.set(form, g);
  }
  return [...groups.values()].sort(
    (a, b) => b.ids.length - a.ids.length || a.form.localeCompare(b.form, "en"),
  );
}
if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const rows = readFileSync(
    new URL("./results/comparison.jsonl", import.meta.url),
    "utf8",
  )
    .trim()
    .split("\n")
    .map(JSON.parse);
  if (
    process.argv.includes("--unsupported") ||
    process.argv.includes("--circular-shapes")
  ) {
    for (const g of process.argv.includes("--circular-shapes")
      ? circularShapes(rows)
      : unsupportedClasses(rows))
      console.log([g.F, g.H, g.group, g.ids.join(" ")].join("\t"));
  } else
    for (const g of rankedIntegrals(rows))
      console.log(
        [g.F, g.H, g.passesUnchecked, g.form, g.ids.join(" ")].join("\t"),
      );
}
