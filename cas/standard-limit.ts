import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
// sin(ax)/(bx) tends to a/b at zero for real rational slopes b ≠ 0.
export function standardLimit(command: Formula) {
  if (
    !Array.isArray(command) ||
    command[0] !== "Limit" ||
    command[2] !== 0 ||
    command.length !== 3
  )
    return;
  const f = command[1];
  if (
    !Array.isArray(f) ||
    f[0] !== "Function" ||
    f.length !== 3 ||
    typeof f[2] !== "string"
  )
    return;
  const body = f[1],
    name = f[2];
  if (
    !Array.isArray(body) ||
    body[0] !== "Divide" ||
    body.length !== 3 ||
    !Array.isArray(body[1]) ||
    body[1][0] !== "Sin" ||
    body[1].length !== 2
  )
    return;
  const ring = new SparseRing([name], "lex");
  function slope(v: Formula) {
    const p = expand(ring, v);
    if (!p || p.terms.some(([e]) => e[0] !== 1)) return;
    return p.terms[0]?.[1] ?? ([0n, 1n] as const);
  }
  const a = slope(body[1][1]),
    b = slope(body[2]);
  if (!a || !b || !b[0]) return;
  const ratio = rational(a[0] * b[1], a[1] * b[0]),
    exact = ring.constant(ratio.join("/"));
  const value = polynomialFormula(exact);
  if (value === undefined) return;
  function assess(v: Formula): Verdict {
    const p = expand(ring, v);
    if (!p || p.terms.some(([e]) => e[0]))
      return {
        status: "unchecked",
        reason: "The proposed limit is outside the exact rational fragment.",
        open: ["limit_value"],
      };
    const artifact = {
      numeratorSlope: a!.map(String),
      denominatorSlope: b!.map(String),
      twoSided: true,
      remainderBound: "|sin(u)-u| <= |u|^3/6",
    };
    return p.equals(exact)
      ? {
          status: "proven",
          reason:
            "The cubic sine remainder bounds the quotient error by a constant times the square of the distance to zero.",
          artifact,
        }
      : {
          status: "refuted",
          reason:
            "The submitted constant differs from the rational two-sided limit.",
          point: {},
          artifact,
        };
  }
  return { value, assess };
}
