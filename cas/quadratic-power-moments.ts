// Polynomial moments of a single quadratic raised to a real parameter.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  degree,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const positive = (f: F): F => ["Greater", f, 0];
const power = (f: F, p: F): F => (p === 0 ? 1 : p === 1 ? f : ["Power", f, p]);
const atZero = (f: F, yes: F, no: F): F =>
  typeof f === "number"
    ? f === 0
      ? yes
      : no
    : ["Which", ["Equal", f, 0], yes, "True", no];
const hasX = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(hasX));
function binomial(i: number, j: number) {
  let n = 1;
  for (let k = 1; k <= j; k++) n = (n * (i + 1 - k)) / k;
  return n;
}
export function quadraticPowerMoments(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex");
  let weight = ring.constant(1),
    quadratic: SparsePolynomial | undefined,
    exponent: F = 0,
    base: F = 0;
  function read(f: F): boolean {
    if (Array.isArray(f) && f[0] === "Multiply" && f.length === 3)
      return read(f[1]) && read(f[2]);
    if (
      Array.isArray(f) &&
      f[0] === "Power" &&
      f.length === 3 &&
      !hasX(f[2]) &&
      typeof f[2] !== "number" &&
      expand(ring, f[2])
    ) {
      const q = expand(ring, f[1]);
      if (q && degree(q) === 2 && !quadratic) {
        quadratic = q;
        exponent = f[2];
        base = f[1];
        return true;
      }
    }
    const p = expand(ring, f);
    if (!p || degree(p) > 8) return false;
    weight = weight.mul(p);
    return degree(weight) <= 8;
  }
  if (!read(input) || !quadratic) return;
  const coeff = (p: SparsePolynomial, i: number) =>
    polynomialFormula(coefficientX(p, i));
  const [c, b, a] = [0, 1, 2].map((j) => coeff(quadratic!, j));
  if (a === undefined || b === undefined || c === undefined) return;
  const h = div(mul(-1, b), mul(2, a)),
    k = sub(c, div(pow(b, 2), mul(4, a))),
    u = sub("x", h);
  const t = add(c, mul(b, "x"));
  let conic: F = 0,
    affine: F = 0,
    plain: F = 0;
  for (let i = 0; i <= degree(weight); i++) {
    const w = coeff(weight, i);
    if (w === undefined) return;
    if (w === 0) continue;
    plain = add(plain, div(mul(w, pow("x", i + 1)), i + 1));
    for (let j = 0; j <= i; j++) {
      const v = mul(w, binomial(i, j)),
        order = j + 1,
        q = div(order, 2);
      const moment = div(
        mul(mul(pow(u, order), power(k, exponent)), [
          "Hypergeometric2F1",
          mul(-1, exponent),
          q,
          add(1, q),
          div(mul(-1, mul(a, pow(u, 2))), k),
        ]),
        order,
      );
      conic = add(conic, mul(mul(v, pow(h, i - j)), moment));
      const d = add(exponent, order),
        primitive = atZero(d, ["Ln", t], div(power(t, d), d));
      affine = add(
        affine,
        div(mul(mul(v, pow(mul(-1, c), i - j)), primitive), pow(b, i + 1)),
      );
    }
  }
  const value = atZero(
    a,
    atZero(b, mul(power(c, exponent), plain), affine),
    conic,
  );
  const premises = [
    positive(base),
    ["Or", ["Equal", a, 0], positive(k)] as F,
  ].map((p, i) => ({
    id: "quadratic-power-" + i,
    expression: mathExpression(p),
  }));
  return {
    method: "integrate polynomial moments about the center of the quadratic",
    premises,
    value: () => value,
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["quadratic_moments"],
          reason: "The submitted centered moments differ.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "Translation gives Q=k+a u². In each polynomial moment u^j the Gauss coefficient (j+1)/(j+1+2n) cancels under differentiation. The binomial series identity extends to the stated real interval where Q/k is positive and the determination of the real power is fixed. For a=0, the affine coordinate uses the logarithm at resonance, and a constant quadratic factors out of the primitive.",
        artifact: {
          center: h,
          centerValue: k,
          polynomialDegree: degree(weight),
          exponent,
        },
      };
    },
  };
}
