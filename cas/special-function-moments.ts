import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const pos = (v: F): F => ["Greater", v, 0];
export function specialFunctionMoments(
  input: F,
  parameters: readonly string[],
) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    guards: F[] = [];
  let leaf: F = input,
    m = 0,
    p = 1;
  function xDegree(v: F) {
    if (v === "x") return 1;
    if (
      typeof v === "object" &&
      v[0] === "Power" &&
      v[1] === "x" &&
      typeof v[2] === "number" &&
      Number.isSafeInteger(v[2])
    )
      return v[2];
  }
  if (
    typeof input === "object" &&
    input.length === 3 &&
    (input[0] === "Multiply" || input[0] === "Divide")
  ) {
    if (input[0] === "Divide" && input[1] === 1) {
      leaf = input[2];
      p = -1;
    } else {
      const first = xDegree(input[1]),
        second = xDegree(input[2]);
      if (first !== undefined && input[0] === "Multiply") {
        leaf = input[2];
        m = first;
      } else if (second !== undefined) {
        leaf = input[1];
        m = input[0] === "Divide" ? -second : second;
      } else return;
    }
  }
  if (
    typeof leaf === "object" &&
    leaf[0] === "Power" &&
    typeof leaf[2] === "number" &&
    Number.isSafeInteger(leaf[2])
  ) {
    p *= leaf[2];
    leaf = leaf[1];
  }
  if (typeof leaf !== "object" || Math.abs(m) > 16 || Math.abs(p) > 16) return;
  let value: F, method: string, reason: string;
  if (leaf[0] === "LambertW" && leaf.length === 2) {
    const u = leaf[1];
    if (
      typeof u !== "object" ||
      (u[0] !== "Multiply" && u[0] !== "Divide") ||
      u[2] !== "x" ||
      hasX(u[1]) ||
      !expand(ring, u[1])
    )
      return;
    const sign = u[0] === "Divide" ? -1 : 1,
      a = u[1],
      b = sign * (m + 1),
      w = leaf;
    guards.push(pos(a), pos(["Re", u]), pos(["Re", w]));
    const E: F = ["Exp", mul(b, w)];
    function moment(k: number): F {
      if (!b) return k === -1 ? ["Ln", w] : div(pow(w, k + 1), k + 1);
      if (k < 0) {
        let t: F = sub(["Ln", w], ["Ein", mul(-b, w)]);
        for (let i = 1; i < -k; i++)
          t = div(sub(mul(b, t), div(E, pow(w, i))), i);
        return t;
      }
      let t: F = div(1, b);
      for (let i = 1; i <= k; i++) t = div(sub(pow(w, i), mul(i, t)), b);
      return mul(t, E);
    }
    value = mul(div(sign, pow(a, b)), add(moment(b + p), moment(b + p - 1)));
    method =
      "substitute the principal Lambert W and integrate exponential moments";
    reason =
      "The defining equation w exp(w)=u makes dx=±x(1+1/w)dw. Integer monomial weights reduce to two exponential moments. Integration by parts gives their finite recurrences, with log(w)−Ein(−bw) at order −1.";
  } else if (
    leaf[0] === "PolyLog" &&
    leaf.length === 3 &&
    leaf[1] === 2 &&
    p === 1 &&
    m >= 0
  ) {
    const z = leaf[2],
      h = m + 1;
    if (
      typeof z !== "object" ||
      z[0] !== "Multiply" ||
      hasX(z[1]) ||
      !expand(ring, z[1])
    )
      return;
    const mon = z[2],
      q =
        mon === "x"
          ? 1
          : typeof mon === "object" &&
              mon[0] === "Power" &&
              mon[1] === "x" &&
              !hasX(mon[2]) &&
              expand(ring, mon[2])
            ? mon[2]
            : undefined;
    if (q === undefined || (typeof q === "number" && q <= 0)) return;
    guards.push(pos(["Re", "x"]), ["Less", ["Re", z], 1]);
    if (typeof q !== "number") guards.push(pos(q));
    value = mul(
      pow("x", h),
      add(
        div(leaf, h),
        mul(
          div(q, h * h),
          add(["Ln", sub(1, z)], mul(z, ["LerchPhi", z, 1, add(1, div(h, q))])),
        ),
      ),
    );
    method = "integrate a dilogarithm monomial using the Lerch transcendent";
    reason =
      "Integrating the dilogarithm series gives coefficients 1/(j²(h+qj)). Exact partial fractions in j yield the displayed dilogarithm, logarithm and Lerch Φ(z,1,1+h/q). The identity continues along the radial segment where z avoids the principal cut.";
  } else if (
    leaf[0] === "ExpIntegralE" &&
    leaf.length === 3 &&
    m === -1 &&
    p === 1
  ) {
    const n = leaf[1],
      z = leaf[2];
    if (
      hasX(n) ||
      !expand(ring, n) ||
      typeof z !== "object" ||
      z[0] !== "Multiply" ||
      z[2] !== "x" ||
      hasX(z[1]) ||
      !expand(ring, z[1])
    )
      return;
    if (n === 1) return;
    guards.push(pos(["Re", z]));
    if (typeof n !== "number") guards.push(["NotEqual", n, 1]);
    value = div(sub(leaf, ["ExpIntegralE", 1, z]), sub(n, 1));
    method = "apply the exponential integral recurrence";
    reason =
      "The derivative E_n′(z)=−E_(n−1)(z) and (n−1)E_n(z)=exp(−z)−z E_(n−1)(z) give the claimed derivative after the linear change of variable.";
  } else if (
    leaf[0] === "HurwitzZeta" &&
    leaf.length === 3 &&
    p === 1 &&
    m >= 0 &&
    m <= 8
  ) {
    const s = leaf[1],
      z = leaf[2],
      P = expand(ring, z);
    if (hasX(s) || !expand(ring, s) || !P || P.terms.some(([v]) => v[0] > 1))
      return;
    const slope = polynomialFormula(coefficientX(P, 1));
    if (!slope) return;
    guards.push(pos(["Re", z]));
    if (typeof slope !== "number") guards.push(["NotEqual", slope, 0]);
    if (s === 2 && m === 1) {
      value = sub(
        div(mul("x", ["Digamma", z]), slope),
        div(["LogGamma", z], pow(slope, 2)),
      );
      reason =
        "The trigamma function is ζ(2,z). Differentiating x ψ(z)/b−log Γ(z)/b² cancels the digamma terms.";
    } else {
      let den: F = 1,
        coefficient = 1;
      value = 0;
      for (let j = 1; j <= m + 2; j++) {
        if (s === j) return;
        if (typeof s !== "number") guards.push(["NotEqual", s, j]);
      }
      for (let j = 1; j <= m + 1; j++) {
        den = mul(den, mul(slope, sub(s, j)));
        value = sub(
          value,
          div(
            mul(
              coefficient,
              mul(pow("x", m - j + 1), ["HurwitzZeta", sub(s, j), z]),
            ),
            den,
          ),
        );
        coefficient *= m - j + 1;
      }
      reason =
        "Differentiating a shifted Hurwitz zeta gives −(s−j)ζ(s−j+1,z). Successive integrations by parts lower the polynomial degree until adjacent terms cancel. The listed orders exclude the pole and vanishing factors.";
    }
    method = "integrate polynomial moments of the Hurwitz zeta function";
  } else return;
  const premises = guards.map((g, i) => ({
    id: "special-moment-" + i,
    expression: mathExpression(g),
  }));
  return {
    method,
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(value) !== JSON.stringify(f))
        return {
          status: "unchecked",
          open: ["special_function_recurrence"],
          reason:
            "The submitted boundary term or order differs from the checked recurrence.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason,
        artifact: { function: leaf[0], degree: m, order: p },
      };
    },
  };
}
