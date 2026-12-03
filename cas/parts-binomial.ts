// Integration by parts with a powered affine weight and an exact logarithmic
// derivative, or a real inverse tangent/hyperbolic tangent of a monomial.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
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
const pos = (x: F): F => ["Greater", x, 0],
  nz = (x: F): F => ["NotEqual", x, 0];
const neg = (x: F): F => mul(-1, x);
const power = (a: F, b: F): F => (b === 0 ? 1 : b === 1 ? a : ["Power", a, b]);
const hasX = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(hasX));
const equal = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
function factors(f: F): F[] {
  return typeof f === "object" && f[0] === "Multiply"
    ? [...factors(f[1]), ...factors(f[2])]
    : [f];
}
export function partsBinomial(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    g = new Map<string, F>();
  const guard = (f: F) => g.set(JSON.stringify(f), f);
  const par = (x: F) => !hasX(x) && expand(ring, x) !== undefined;
  function affine(f: F) {
    const P = expand(ring, f);
    if (!P || degree(P) !== 1) return;
    const a = polynomialFormula(coefficientX(P, 0)),
      b = polynomialFormula(coefficientX(P, 1));
    if (a === undefined || b === undefined) return;
    return { a, b };
  }
  // Read A+B*g literally, so the boundary term retains the original determination.
  function special(f: F): { A: F; B: F; h: string; u: F } | undefined {
    if (typeof f !== "object") return;
    if (["Ln", "Arctan", "Arctanh"].includes(f[0]) && f.length === 2)
      return { A: 0, B: 1, h: f[0], u: f[1] };
    if (f[0] === "Add" || f[0] === "Multiply") {
      for (const [a, b] of [
        [f[1], f[2]],
        [f[2], f[1]],
      ])
        if (par(a)) {
          const inner = special(b);
          if (inner)
            return {
              ...inner,
              A: f[0] === "Add" ? add(a, inner.A) : mul(a, inner.A),
              B: f[0] === "Add" ? inner.B : mul(a, inner.B),
            };
        }
    }
  }
  const fs = factors(input);
  const at = fs.findIndex((f) => special(f));
  if (at < 0) return;
  const l = fs[at],
    s = special(l)!;
  let t: F = "x",
    offset: F = 0,
    slope: F = 1,
    m: F = 0,
    coeff: F = 1;
  for (const [j, f] of fs.entries()) {
    if (j === at) continue;
    if (par(f)) {
      coeff = mul(coeff, f);
      continue;
    }
    if (m !== 0) return;
    const powerTerm = typeof f === "object" && f[0] === "Power";
    const T = powerTerm ? f[1] : f,
      exponent = powerTerm ? f[2] : 1,
      aff = affine(T);
    if (!aff || !par(exponent)) return;
    t = T;
    m = exponent;
    offset = aff.a;
    slope = aff.b;
  }
  const M = typeof m === "number" ? m + 1 : add(m, 1);
  if (typeof M === "number" && M <= 0) return;
  guard(pos(t));
  if (typeof M !== "number") guard(pos(M));
  if (slope !== 1) guard(nz(slope));
  const moments: { a: F; b: F; n: F; mu: F }[] = [];
  // u(x)=a+b t^n in the weight coordinate t.
  function monomial(f: F): { a: F; b: F; n: F } | undefined {
    const aff = affine(f);
    if (aff)
      return {
        a: offset === 0 ? aff.a : sub(aff.a, div(mul(aff.b, offset), slope)),
        b: div(aff.b, slope),
        n: 1,
      };
    if (typeof f !== "object") return;
    if (
      f[0] === "Power" &&
      par(f[2]) &&
      (equal(f[1], t) || (offset === 0 && f[1] === "x"))
    ) {
      if (f[1] === "x" && slope !== 1) guard(pos(slope));
      return { a: 0, b: equal(f[1], t) ? 1 : power(slope, neg(f[2])), n: f[2] };
    }
    if (f[0] === "Add" || f[0] === "Multiply")
      for (const [a, b] of [
        [f[1], f[2]],
        [f[2], f[1]],
      ])
        if (par(a)) {
          const o = monomial(b);
          if (o)
            return f[0] === "Add"
              ? { ...o, a: add(a, o.a) }
              : { ...o, a: mul(a, o.a), b: mul(a, o.b) };
        }
  }
  // dJ/dt=t^(mu-1)/(a+b*t^n). On the chart a and the denominator have
  // the same sign the principal Gauss argument is below 1. No branch jump.
  function J(a: F, b: F, n: F, mu: F): F {
    const c = add(a, mul(b, power(t, n)));
    const whenZero = (v: F, yes: F, no: F): F =>
      typeof v === "number"
        ? v === 0
          ? yes
          : no
        : ["Which", ["Equal", v, 0], yes, "True", no];
    const primitivePower = (k: F): F =>
      whenZero(k, ["Ln", t], div(power(t, k), k));
    const k =
      typeof mu === "number" && typeof n === "number" ? mu - n : sub(mu, n);
    const monomial = div(primitivePower(k), b);
    if (a === 0) {
      guard(nz(b));
      return monomial;
    }
    const q = div(mu, n);
    guard(pos(mu));
    guard(["Or", ["Equal", a, 0], ["Equal", n, 0], pos(n)]);
    guard(nz(c));
    guard(["Or", ["Equal", a, 0], ["Equal", n, 0], pos(div(c, a))]);
    moments.push({ a, b, n, mu });
    const gauss = div(
      mul(power(t, mu), [
        "Hypergeometric2F1",
        1,
        q,
        add(1, q),
        neg(div(mul(b, power(t, n)), a)),
      ]),
      mul(a, mu),
    );
    return whenZero(
      n,
      div(primitivePower(mu), add(a, b)),
      whenZero(a, monomial, gauss),
    );
  }
  let correction: F = 0;
  if (s.h === "Ln") {
    guard(pos(s.u));
    function logarithm(f: F, order: F): boolean {
      if (!hasX(f)) return par(f);
      if (typeof f === "object" && (f[0] === "Multiply" || f[0] === "Divide"))
        return (
          logarithm(f[1], order) &&
          logarithm(f[2], f[0] === "Divide" ? neg(order) : order)
        );
      if (typeof f === "object" && f[0] === "Power" && par(f[2])) {
        guard(pos(f[1]));
        return logarithm(f[1], mul(order, f[2]));
      }
      const d = monomial(f);
      if (!d) return false;
      guard(nz(f));
      correction = add(
        correction,
        mul(mul(order, mul(d.b, d.n)), J(d.a, d.b, d.n, add(M, d.n))),
      );
      return true;
    }
    if (!logarithm(s.u, 1)) return;
  } else {
    const d = monomial(s.u);
    if (!d) return;
    const { a, b, n } = d;
    if (s.h === "Arctanh") {
      guard(pos(add(1, s.u)));
      guard(pos(sub(1, s.u)));
      const sides = add(
        J(sub(1, a), neg(b), n, add(M, n)),
        J(add(1, a), b, n, add(M, n)),
      );
      correction = mul(div(mul(b, n), 2), sides);
    } else if (a === 0) {
      correction = mul(mul(b, n), J(1, pow(b, 2), mul(2, n), add(M, n)));
    } else return;
  }
  const value = div(
    mul(coeff, sub(mul(power(t, M), l), mul(s.B, correction))),
    mul(slope, M),
  );
  const premises = [...g.values()].map((f, i) => ({
    id: "parts-domain-" + i,
    expression: mathExpression(f),
  }));
  return {
    method:
      "integrate by parts and evaluate the rational binomial differential",
    value: () => value,
    premises,
    assess(f: F): Verdict {
      if (!equal(f, value))
        return {
          status: "unchecked",
          open: ["parts_binomial_residual"],
          reason: "The boundary term or one of its binomial moments differs.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "In the affine weight coordinate the boundary term differentiates to the input plus t^(m+1) times the derivative of the submitted logarithm or inverse function. Logarithmic differentiation or the two simple fractions of 1/(1-u²) give the recorded binomial moments. Their Gauss coefficients integrate the geometric series and continue on the stated real interval.",
        artifact: { weight: t, exponent: m, operation: s.h, moments },
      };
    },
  };
}
