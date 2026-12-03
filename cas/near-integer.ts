import { expPiRootDifference } from "./evaluation-enclosure.ts";
import { format } from "../prototypes/polynomial-factorization/polynomial.ts";
import { translate } from "./normalize-mathjson.mjs";
import { scalar } from "./local-limits.ts";
import type { Verdict } from "./trace.ts";
function integer(f: unknown): bigint | undefined {
  if (typeof f === "number" && Number.isSafeInteger(f)) return BigInt(f);
  if (
    f &&
    typeof f === "object" &&
    Object.keys(f).length === 1 &&
    "num" in f &&
    typeof f.num === "string" &&
    /^-?\d{1,128}$/.test(f.num)
  )
    return BigInt(f.num);
}
function exponential(f: unknown) {
  if (!Array.isArray(f) || f.length !== 2 || f[0] !== "Exp") return;
  const a = f[1];
  if (!Array.isArray(a) || a[0] !== "Multiply" || a.length !== 3) return;
  const r = a[1] === "Pi" ? a[2] : a[2] === "Pi" ? a[1] : undefined;
  if (
    Array.isArray(r) &&
    r.length === 2 &&
    r[0] === "Sqrt" &&
    Number.isSafeInteger(r[1])
  )
    return Number(r[1]);
}
function difference(f: unknown) {
  if (!Array.isArray(f) || f.length !== 3) return;
  if (f[0] === "Subtract") {
    const n = exponential(f[1]),
      offset = integer(f[2]);
    if (n !== undefined && offset !== undefined) return { n, offset };
  }
  if (f[0] === "Add")
    for (const [a, b] of [
      [f[1], f[2]],
      [f[2], f[1]],
    ]) {
      const n = exponential(a),
        i = integer(b);
      if (n !== undefined && i !== undefined) return { n, offset: -i };
    }
}
export function nearInteger(source: Record<string, unknown>) {
  if (Object.keys(source).some((k) => k !== "command")) return;
  const cmd = translate(source.command);
  if (!Array.isArray(cmd) || cmd.length !== 2 || cmd[0] !== "Simplify") return;
  const request = difference(cmd[1]);
  if (!request) return;
  const { n, offset } = request,
    range = expPiRootDifference(n, offset);
  if (!range) return;
  const [lo, hi] = range;
  if (lo[0] <= 0n && hi[0] >= 0n) return;
  const artifact = {
    interval: range.map(format),
    sign: lo[0] > 0n ? "positive" : "negative",
    workingPrecisionBits: 160,
    method:
      "Machin identity, integer square-root bounds, Taylor tail and repeated squaring",
  };
  const value = [
    "Add",
    { num: String(-offset) },
    ["Exp", ["Multiply", "Pi", ["Sqrt", n]]],
  ];
  function assess(raw: unknown): Verdict {
    const f = translate(raw),
      d = difference(f);
    if (d?.n === n && d.offset === offset)
      return {
        status: "proven",
        reason:
          "The exact symbolic difference is preserved. Directed rational bounds enclose it strictly on one side of zero.",
        artifact,
      };
    const integral = integer(f);
    const v = integral === undefined ? scalar(f) : ([integral, 1n] as const);
    if (
      d?.n === n ||
      (v && (v[0] * lo[1] < lo[0] * v[1] || v[0] * hi[1] > hi[0] * v[1]))
    )
      return {
        status: "refuted",
        reason:
          "The submitted value differs from the exact difference, by its offset or by the rational enclosure.",
        point: {},
        artifact,
      };
    return {
      status: "unchecked",
      reason:
        "The candidate still needs an exact identity with the original difference.",
      open: ["exact_near_integer_difference"],
    };
  }
  return { value, assess };
}
