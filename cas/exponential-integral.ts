import {
  read,
  signs,
  derivative,
  Unsupported,
  type Expr,
} from "../prototypes/guided-integration/expressions.ts";
import { checkEqual } from "../prototypes/guided-integration/check.ts";
import { type Formula, polynomial } from "./logarithmic.ts";
import { quotientRemainder } from "../prototypes/polynomial-factorization/polynomial.ts";
import { latex, mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
function node(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f.length === n + 1 && f[0] === h;
}
function smooth(f: Formula) {
  try {
    const v = read(f, "x");
    if (JSON.stringify(v).includes('"C"')) return;
    signs(v);
    return v;
  } catch (e) {
    if (!(e instanceof Unsupported)) throw e;
  }
}
const equal = (a: Expr, b: Expr) => checkEqual(a, b, "x").status === "proven";
function nonzeroWhereDefined(g: Expr, d: Expr) {
  if ((signs(g) & 2) === 0 || equal(g, d)) return true;
  // g=P/Q is smooth here. If D is a multiple of P then D ≠ 0 implies g ≠ 0.
  const p = polynomial(node(g, "Divide", 2) ? g[1] : g),
    divisor = polynomial(d);
  if (!p?.at(-1)?.[0] || !divisor) return false;
  const { remainder } = quotientRemainder(divisor, p);
  return remainder.length === 1 && remainder[0][0] === 0n;
}
export function exponentialIntegral(input: Formula) {
  if (!node(input, "Divide", 2)) return;
  const n = input[1],
    d = smooth(input[2]);
  if (d === undefined || equal(d, 0)) return;
  const factors = node(n, "Multiply", 2)
    ? [
        [n[1], n[2]],
        [n[2], n[1]],
      ]
    : [[n, 1 as Formula]];
  for (const [wave, weight] of factors) {
    if (!node(wave, "Exp", 1)) continue;
    const g = smooth(wave[1]),
      w = smooth(weight);
    if (g === undefined || w === undefined || !nonzeroWhereDefined(g, d))
      continue;
    const matches = (h: Expr) =>
      equal(["Multiply", d, derivative(h, "x")], ["Multiply", w, h]);
    if (!matches(g)) continue;
    const premises =
      (signs(d) & 2) === 0
        ? []
        : [
            {
              id: "denominator-nonzero",
              expression: {
                ...mathExpression(["NotEqual", d, 0]),
                latex: latex(d) + "\\\\ne 0",
              },
            },
          ];
    function assess(v: Formula): Verdict {
      const h = node(v, "ExpIntegralEi", 1) ? smooth(v[1]) : undefined;
      if (h === undefined || !equal(h, g!) || !matches(h))
        return {
          status: "unchecked",
          reason:
            "The submitted exponential integral has an open argument or derivative identity.",
          open: ["exponential_integral_chain_rule"],
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The real exponential integral is differentiable at the nonzero phase. Clearing the original denominator reduces its derivative to an exact identity.",
        artifact: {
          phase: h,
          denominator: d,
          originalWeight: w,
          derivative: derivative(h, "x"),
          constants: "one per connected component",
        },
      };
    }
    return {
      premises,
      method: "substitution in the exponential integral",
      value: (): Formula => ["ExpIntegralEi", g],
      assess,
    };
  }
}
