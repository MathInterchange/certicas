import type { Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);

export function eulerConjugate(input: F, parameters: readonly string[]) {
  if (!is(input, "Divide") || input.length !== 3) return;
  const [_, top, bottom] = input,
    ring = new SparseRing(["x", ...parameters], "lex");
  const scalar = (f: F) => {
    const a = expand(ring, f);
    return a && a.terms.every(([v]) => v[0] === 0);
  };
  const guards: F[] = [];
  let value: F,
    method: string,
    reason: string,
    coordinate: F,
    complexVariable = true;
  if (
    is(bottom, "Sqrt") &&
    is(top, "Power") &&
    scalar(top[2]) &&
    is(top[1], "Add") &&
    top[1].length === 3
  ) {
    const y = top[1],
      u = same(y[2], bottom) ? y[1] : same(y[1], bottom) ? y[2] : undefined;
    if (u === undefined) return;
    const P = expand(ring, bottom[1]),
      U = expand(ring, u);
    if (!P || !U) return;
    // Q−u² constant and u′ a nonzero scalar slope.
    if (differentiateX(P.sub(U.mul(U))).terms.length) return;
    const D = differentiateX(U);
    if (!D.terms.length || D.terms.some(([v]) => v[0] !== 0)) return;
    const slope = polynomialFormula(D);
    if (slope === undefined) return;
    if (typeof slope !== "number") guards.push(["NotEqual", slope, 0]);
    guards.push(["Greater", ["Re", bottom[1]], 0], ["Greater", ["Re", y], 0]);
    coordinate = y;
    const k = top[2];
    value = div(
      ["Which", ["Equal", k, 0], ["Ln", y], "True", div(top, k)],
      slope,
    );
    method = "integrate powers of an Euler conjugate";
    reason =
      "For y=u+√Q, the exact identities Q′=2u u′ and constant u′ give y′=u′ y/√Q. The power rule yields y^k/(k u′) and its zero-exponent branch is log(y)/u′.";
  } else if (bottom === "x" && is(top, "Exp") && is(top[1], "Arccsch")) {
    const arg = top[1][1],
      parts = is(arg, "Multiply") ? arg.slice(1) : [arg];
    let order: F = 0;
    for (const f of parts) {
      if (scalar(f)) continue;
      if (f === "x") order = add(order, 1);
      else if (is(f, "Power") && f[1] === "x" && scalar(f[2]))
        order = add(order, f[2]);
      else return;
    }
    if (order === 0) return;
    const reciprocal = div(1, arg);
    const y = add(reciprocal, ["Sqrt", add(1, ["Power", reciprocal, 2])]);
    coordinate = y;
    complexVariable = false;
    guards.push(
      ["Greater", "x", 0],
      ["Greater", arg, 0],
      ["NotEqual", order, 0],
    );
    value = div(mul(-1, add(y, ["Ln", div(sub(y, 1), add(y, 1))])), order);
    method = "rationalize the exponential of an inverse hyperbolic cosecant";
    reason =
      "For t=arcsinh(1/arg), x t′=−n tanh(t) since x arg′=n arg. With y=exp(t)=1/arg+√(1+1/arg²)>1, exp(t) dx/x=−(y²+1)dy/[n(y²−1)]. The two real logarithmic poles give the submitted primitive.";
  } else return;
  const premises = guards.map((g, i) => ({
    id: "conjugate-chart-" + i,
    expression: mathExpression(g),
  }));
  return {
    method,
    complexVariable,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      return same(v, value)
        ? {
            status: "proven",
            used: premises.map((p) => p.id),
            reason,
            artifact: { coordinate },
          }
        : {
            status: "unchecked",
            open: ["euler_conjugate_identity"],
            reason:
              "The submitted coordinate or coefficient differs from the checked reduction.",
          };
    },
  };
}
