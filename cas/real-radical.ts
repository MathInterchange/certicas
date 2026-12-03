// Real embeddings of Q(sqrt(discriminant)). The generator denotes the positive root.
import {
  polynomialRing,
  quadraticExtension,
  rationalSquareRoot,
  QQ,
  type Scalar,
} from "../prototypes/polynomial-factorization/rings.ts";
import {
  format,
  type Rational,
  times,
  rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { literal, polynomial, type Formula } from "./logarithmic.ts";
export function realRadical(delta: Rational) {
  if (delta[0] <= 0n) return;
  const D = literal(delta);
  if (D === undefined) return;
  const sqrt = rationalSquareRoot(delta);
  const [field, s] = sqrt
    ? ([QQ, QQ.element(format(sqrt))] as const)
    : quadraticExtension(
        polynomialRing(QQ, "t")[0].fromCoefficients([
          format([-delta[0], delta[1]]),
          0,
          1,
        ]),
        "s",
      );
  const coeff = (q: Rational) => field.element(format(q));
  function expression(v: Scalar): Formula | undefined {
    const re = literal(v.a),
      im = literal(v.b);
    if (re === undefined || im === undefined) return;
    if (im === 0) return re;
    const radical: Formula = ["Sqrt", D!];
    const term: Formula = im === 1 ? radical : ["Multiply", im, radical];
    return re === 0 ? term : ["Add", re, term];
  }
  function constant(f: Formula): Scalar | undefined {
    const p = polynomial(f);
    if (p?.length === 1) return coeff(p[0]);
    if (typeof f !== "object") return;
    const [h, l, r] = f;
    if (h === "Sqrt" && f.length === 2) {
      const arg = polynomial(l);
      if (arg?.length !== 1 || arg[0][0] < 0n) return;
      const direct = rationalSquareRoot(arg[0]);
      if (direct) return coeff(direct);
      const relative = rationalSquareRoot(
        times(arg[0], rational(delta[1], delta[0])),
      );
      if (relative) return s.mul(coeff(relative));
      return;
    }
    const u = constant(l);
    if (!u) return;
    if (h === "Negate" && f.length === 2) return u.neg();
    if (f.length !== 3) return;
    const v = constant(r);
    if (!v) return;
    if (h === "Multiply") return u.mul(v);
    if (h === "Divide" && !v.equals(0)) return u.div(v);
    if (h === "Add") return u.add(v);
    if (h === "Subtract") return u.sub(v);
  }
  // Coefficients of an affine expression over the same field.
  function affine(f: Formula): [Scalar, Scalar] | undefined {
    if (f === "x") return [field.element(0), field.element(1)];
    const c = constant(f);
    if (c) return [c, field.element(0)];
    if (typeof f !== "object" || f.length !== 3) return;
    const l = affine(f[1]),
      r = affine(f[2]);
    if (!l || !r) return;
    if (f[0] === "Divide" && r[1].equals(0) && !r[0].equals(0))
      return [l[0].div(r[0]), l[1].div(r[0])];
    if (f[0] === "Add") return [l[0].add(r[0]), l[1].add(r[1])];
    if (f[0] === "Subtract") return [l[0].sub(r[0]), l[1].sub(r[1])];
    if (f[0] === "Multiply" && (l[1].equals(0) || r[1].equals(0)))
      return [l[0].mul(r[0]), l[0].mul(r[1]).add(l[1].mul(r[0]))];
  }
  return { field, s, coeff, expression, constant, affine };
}
