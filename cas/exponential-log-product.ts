import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function application(
  f: Formula,
  op: string,
  arity: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === op && f.length === arity + 1;
}
function multiplier(f: Formula, factor: Formula): Formula | undefined {
  if (same(f, factor)) return 1;
  if (!application(f, "Multiply", 2)) return;
  if (same(f[1], factor)) return f[2];
  if (same(f[2], factor)) return f[1];
}

// Recover T from the log-free term of (exp(g) T log(u))' after
// multiplying by u / exp(g). The input itself requires u > 0.
export function exponentialLogProduct(input: Formula) {
  if (!application(input, "Divide", 2) || !application(input[1], "Multiply", 2))
    return;
  const [, numerator, denominator] = input;
  const found = numerator.slice(1).find((f) => application(f, "Exp", 1));
  if (!found || !application(found, "Exp", 1)) return;
  const exponential = found;
  const sum = multiplier(numerator, exponential);
  if (sum === undefined || !application(sum, "Add", 2)) return;
  const log: Formula = ["Ln", denominator];
  const left = multiplier(sum[1], log),
    right = multiplier(sum[2], log);
  if ((left === undefined) === (right === undefined)) return;
  const ring = new SparseRing(["x"], "lex");
  const u = expand(ring, denominator),
    g = expand(ring, exponential[1]);
  const plain = expand(ring, left === undefined ? sum[1] : sum[2]);
  const logged = expand(ring, (left ?? right)!);
  if (!u || !g || !plain || !logged) return;
  const du = differentiateX(u),
    dg = differentiateX(g);
  if (du.terms.length !== 1 || du.terms[0][0][0] !== 0) return;
  const [n, d] = du.terms[0][1];
  const proposed = plain.scale(rational(d, n));
  if (!u.mul(differentiateX(proposed).add(dg.mul(proposed))).equals(logged))
    return;
  const t = polynomialFormula(proposed);
  if (t === undefined) return;
  const value = (): Formula => [
    "Multiply",
    exponential,
    t === 1 ? log : ["Multiply", t, log],
  ];
  function assess(candidate: Formula): Verdict {
    const rest = multiplier(candidate, exponential);
    const coefficient = rest === undefined ? undefined : multiplier(rest, log);
    const actual =
      coefficient === undefined ? undefined : expand(ring, coefficient);
    if (
      actual &&
      du.mul(actual).equals(plain!) &&
      u!.mul(differentiateX(actual).add(dg.mul(actual))).equals(logged!)
    )
      return {
        status: "proven",
        used: ["log-positive"],
        reason:
          "On the positive logarithm domain, the product and chain rules recover both numerator coefficients after clearing the original denominator.",
        artifact: { identity: "u F' / exp(g) = u' T + u (T' + g' T) log(u)" },
      };
    return {
      status: "unchecked",
      reason: "The submitted product has an open derivative identity.",
      open: ["logarithmic_product_derivative"],
    };
  }
  return {
    value,
    assess,
    base: denominator,
    method: "recognize the derivative of an exponential times a logarithm",
  };
}
