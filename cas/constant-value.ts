import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import { numberValue } from "./logarithmic.ts";
import {
  format,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

// A MathJSON Rational may spell either integer as an exact decimal
// significand times a nonnegative power of ten (e.g. {"num":"1e+30"}).
function integerLiteral(f: unknown): bigint | undefined {
  if (typeof f === "number" && Number.isSafeInteger(f)) return BigInt(f);
  if (
    !f ||
    typeof f !== "object" ||
    Object.keys(f).length !== 1 ||
    !("num" in f) ||
    typeof f.num !== "string"
  )
    return;
  const m = /^(-?\d{1,2048})(?:[eE]\+?(\d{1,4}))?$/.exec(f.num);
  if (!m || Number(m[2] ?? 0) > 2048) return;
  return BigInt(m[1]) * 10n ** BigInt(m[2] ?? 0);
}
function submitted(f: unknown) {
  if (Array.isArray(f) && f[0] === "Rational" && f.length === 3) {
    const n = integerLiteral(f[1]),
      d = integerLiteral(f[2]);
    if (n !== undefined && d) return rational(n, d);
  }
  return scalar(translate(f));
}
export function rationalResult(q: Rational, reason: string, artifact: unknown) {
  function assess(candidate: unknown): Verdict {
    const v = submitted(candidate);
    if (!v)
      return {
        status: "unchecked",
        reason:
          "The submitted constant has an unresolved exact rational value.",
        open: ["exact_constant"],
      };
    if (format(v) !== format(q))
      return {
        status: "refuted",
        reason: "The submitted rational differs from the exact constant.",
        point: {},
        artifact,
      };
    return { status: "proven", reason, artifact };
  }
  return { value: numberValue(q), assess };
}
