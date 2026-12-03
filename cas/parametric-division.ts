// Pseudo-division over Q[parameters] keeps the polynomial identities valid
// when a leading coefficient vanishes. Each resulting degree has its own branch.
import type { SparsePolynomial } from "./sparse.ts";
import {
  coefficientX,
  differentiateX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { parametricRational } from "./parametric-rational.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
export function rationalCoordinate(
  n: SparsePolynomial,
  d: SparsePolynomial,
  parameters: readonly string[],
) {
  const degree = (p: SparsePolynomial) => p.terms[0]?.[0][0] ?? 0;
  if (degree(n) > 16 || degree(d) > 2 || !d.terms.length) return;
  const N = polynomialFormula(n),
    D = polynomialFormula(d);
  if (N === undefined || D === undefined) return;
  if (degree(n) <= 2 && degree(d) > 0) {
    const plan = parametricRational(["Divide", N, D], parameters, true),
      value = plan?.value();
    if (!plan || value === undefined) return;
    const proof = plan.assess(value);
    return proof.status === "proven"
      ? { value, artifact: proof.artifact }
      : undefined;
  }
  const ring = n.ring,
    x = ring.generator("x"),
    one = ring.constant(1);
  function primitive(p: SparsePolynomial) {
    const out = polynomialFormula(p, true),
      checked = out !== undefined ? expand(ring, out) : undefined;
    if (checked && differentiateX(checked).equals(p)) return out;
  }
  const witnesses: unknown[] = [];
  function branch(q: SparsePolynomial): Formula | undefined {
    const m = degree(q),
      head = coefficientX(q, m),
      H = polynomialFormula(head),
      Q = polynomialFormula(q);
    if (H === undefined || Q === undefined) return;
    if (!m) {
      const v = primitive(n);
      return v === undefined ? undefined : ["Divide", v, H];
    }
    let rem = n,
      quot = ring.constant(0),
      scale = one;
    while (degree(rem) >= m && rem.terms.length) {
      const monomial = coefficientX(rem, degree(rem)).mul(
        x.pow(degree(rem) - m),
      );
      rem = head.mul(rem).sub(monomial.mul(q));
      quot = head.mul(quot).add(monomial);
      scale = head.mul(scale);
    }
    if (!scale.mul(n).equals(quot.mul(q).add(rem))) return;
    const P = primitive(quot),
      R = polynomialFormula(rem),
      S = polynomialFormula(scale);
    if (P === undefined || R === undefined || S === undefined) return;
    let tail: Formula = 0,
      receipt: Verdict | undefined;
    if (rem.terms.length) {
      const plan = parametricRational(["Divide", R, Q], parameters, true),
        v = plan?.value();
      if (!plan || v === undefined) return;
      receipt = plan.assess(v);
      if (receipt.status !== "proven") return;
      tail = v;
    }
    witnesses.push({
      degree: m,
      scale: S,
      quotient: polynomialFormula(quot),
      remainder: R,
      reciprocal: receipt?.artifact,
    });
    const v: Formula = ["Divide", ["Add", P, tail], S];
    if (typeof H === "number") return v;
    const lower = branch(q.sub(head.mul(x.pow(m))));
    return lower === undefined
      ? undefined
      : ["Which", ["Equal", H, 0], lower, "True", v];
  }
  const value = branch(d);
  return value === undefined
    ? undefined
    : {
        value,
        artifact: {
          polynomialDivisions: witnesses,
          domain: "original nonzero denominator",
        },
      };
}
