// A finite sum over all algebraic poles, including their multiplicities.
// Coefficient polynomials retain the parameters until the sum is evaluated.
import { type Formula as F } from "./logarithmic.ts";
import { SparseRing, type SparsePolynomial as Poly } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

export const plusF = (a: F, b: F): F =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
export const minusF = (a: F, b: F): F => (b === 0 ? a : ["Subtract", a, b]);
export const timesF = (a: F, b: F): F =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
export const powerF = (a: F, n: number): F =>
  n === 0 ? 1 : n === 1 ? a : ["Power", a, n];
export const overF = (a: F, b: F): F => (b === 1 ? a : ["Divide", a, b]);
export const degree = (p: Poly) => p.terms[0]?.[0][0] ?? 0;
type Fraction = [Poly, Poly];

export function rationalFraction(
  f: F,
  ring: SparseRing,
  guards: Map<string, F>,
): Fraction | undefined {
  const p = expand(ring, f);
  if (p) return [p, ring.constant(1)];
  if (typeof f !== "object") return;
  const [op, u, v] = f;
  const a = rationalFraction(u, ring, guards);
  if (!a) return;
  function guard(q: F) {
    if (typeof q !== "number")
      guards.set(JSON.stringify(q), ["NotEqual", q, 0]);
  }
  if (op === "Negate" && f.length === 2) return [a[0].scale([-1n, 1n]), a[1]];
  if (f.length !== 3) return;
  if (op === "Power") {
    if (
      typeof v !== "number" ||
      !Number.isSafeInteger(v) ||
      v === 0 ||
      Math.abs(v) > 32
    )
      return;
    if (v < 0) {
      if (!a[0].terms.length) return;
      guard(u);
    }
    return [
      a[v < 0 ? 1 : 0].pow(Math.abs(v)),
      a[v < 0 ? 0 : 1].pow(Math.abs(v)),
    ];
  }
  if (!["Add", "Subtract", "Multiply", "Divide"].includes(op)) return;
  const b = rationalFraction(v, ring, guards);
  if (!b) return;
  if (op === "Divide") {
    if (!b[0].terms.length) return;
    guard(v);
    return [a[0].mul(b[1]), a[1].mul(b[0])];
  }
  if (op === "Multiply") return [a[0].mul(b[0]), a[1].mul(b[1])];
  const t = a[0].mul(b[1]),
    s = b[0].mul(a[1]);
  return [op === "Add" ? t.add(s) : t.sub(s), a[1].mul(b[1])];
}
export function coefficients(p: Poly): F[] | undefined {
  const n = degree(p);
  if (n > 64) return;
  const out: F[] = [];
  for (let i = 0; i <= n; i++) {
    const c = polynomialFormula(coefficientX(p, i));
    if (c === undefined) return;
    out.push(c);
  }
  return out;
}
export function poleSum(n: F[], d: F[], point: F): F {
  return ["LaurentPoleSum", ["List", ...n], ["List", ...d], point];
}
export function poleStudy(
  value: F,
  guards: F[],
  method: string,
  argument: string,
  artifact: object,
) {
  const premises = guards.map((g, i) => ({
    id: "domain-" + (i + 1),
    expression: mathExpression(g),
  }));
  return {
    method,
    premises,
    value: () => value,
    assess(proposal: F): Verdict {
      if (JSON.stringify(proposal) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["laurent_coefficients_and_coordinate"],
          reason:
            "The submitted coefficients or coordinate differ from the checked expansion.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          argument +
          " Polynomial division determines the polynomial part. At every distinct pole r of multiplicity m, Taylor division of N(r+s) by D(r+s)/s^m through degree m−1 gives all principal coefficients. The difference after subtracting these parts is proper with no poles, hence zero. Powers and the component logarithms have the required derivatives, including after a degree drop or pole collision.",
        artifact,
      };
    },
  };
}
export function rationalPolePrimitive(input: F, parameters: readonly string[]) {
  const guards = new Map<string, F>(),
    ring = new SparseRing(["x", ...parameters], "lex"),
    frac = rationalFraction(input, ring, guards);
  if (!frac || !degree(frac[1])) return;
  const [n, d] = frac.map(coefficients);
  if (!n || !d) return;
  return poleStudy(
    poleSum(n, d, "x"),
    [...guards.values()],
    "integrate by polynomial division and Laurent coefficients at every pole",
    "Exact fraction arithmetic reconstructs the original rational function on its declared domain.",
    { numerator: n, denominator: d },
  );
}
