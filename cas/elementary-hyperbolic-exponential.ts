import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  rationalFraction,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
export function elementaryHyperbolicExponential(
  input: F,
  parameters: readonly string[],
) {
  const R = new SparseRing(["x", ...parameters], "lex"),
    guards: F[] = [];
  const affine = (u: F) => {
    const a = expand(R, u);
    if (!a || a.terms.some(([v]) => v[0] > 1)) return;
    return [
      polynomialFormula(coefficientX(a, 0)),
      polynomialFormula(coefficientX(a, 1)),
    ];
  };
  let value: F, method: string, reason: string, t: F;
  if (is(input, "Multiply") && input.length === 3) {
    const [E, A] = is(input[1], "Exp")
      ? [input[1], input[2]]
      : [input[2], input[1]];
    if (
      !is(E, "Exp") ||
      E.length !== 2 ||
      !is(A, "Arctan") ||
      A.length !== 2 ||
      !is(A[1], "Csch") ||
      A[1].length !== 2
    )
      return;
    t = E[1];
    const d = affine(t)?.[1];
    if (!d || expand(R, sub(t, A[1][1]))?.terms.length !== 0) return;
    const two = mul(2, t),
      boundary = add(mul(E, A), ["Ln", add(1, ["Exp", two])]);
    guards.push(["NotEqual", d, 0], ["NotEqual", t, 0]);
    value = div(boundary, d);
    method =
      "integrate an exponential times inverse tangent of a hyperbolic cosecant by parts";
    reason =
      "For a real nonzero affine phase t, d atan(csch t)/dt=−sech t. The boundary term exp(t) atan(csch t) therefore leaves exp(t) sech(t), the exact derivative of log(1+exp(2t)).";
  } else if (
    is(input, "Divide") &&
    input.length === 3 &&
    is(input[2], "Exp") &&
    input[2].length === 2 &&
    is(input[2][1], "Arccoth") &&
    input[2][1].length === 2
  ) {
    t = input[2][1][1];
    const axis = affine(t);
    if (!axis || axis[0] !== 0 || !axis[1]) return;
    const parts = is(input[1], "Multiply") ? input[1].slice(1) : [input[1]],
      i = parts.findIndex((p) => is(p, "Sqrt"));
    if (i < 0 || parts.length > 2) return;
    const root = parts[i];
    if (
      !is(root, "Sqrt") ||
      root.length !== 2 ||
      !is(root[1], "Subtract") ||
      root[1].length !== 3
    )
      return;
    const c = root[1][1],
      q = affine(c);
    if (!q || q[1] !== 0) return;
    const holes = new Map<string, F>(),
      a = rationalFraction(root[1][2], R, holes),
      b = rationalFraction(div(c, t), R, holes);
    if (!a || !b || !a[0].mul(b[1]).equals(b[0].mul(a[1]))) return;
    const w = parts.length === 1 ? 1 : parts[1 - i];
    const m =
      w === 1
        ? 0
        : w === "x"
          ? 1
          : is(w, "Power") && w.length === 3 && w[1] === "x"
            ? w[2]
            : undefined;
    if (typeof m !== "number" || !Number.isSafeInteger(m) || m < 0 || m > 12)
      return;
    const S: F = ["Sqrt", mul(t, add(t, 1))];
    let current: F = mul(2, ["Arcsinh", ["Sqrt", t]]),
      prior: F = current;
    for (let j = 1; j <= m + 1; j++) {
      prior = current;
      current = sub(
        div(mul(["Power", t, j - 1], S), j),
        mul(div(2 * j - 1, 2 * j), prior),
      );
    }
    value = mul(
      div(["Sqrt", c], ["Power", axis[1], m + 1]),
      sub(current, prior),
    );
    guards.push(
      ...holes.values(),
      ["Greater", c, 0],
      ["Greater", t, 0],
      ["NotEqual", t, 1],
      ["Or", ["Greater", t, 1], ["Less", ["Im", ["Arccoth", t]], 0]],
    );
    method =
      "reduce the real principal hyperbolic exponential to quadratic-root moments";
    reason =
      "On t>1 the principal radicals give sqrt(c)(t−1)/sqrt(t(t+1)). On 0<t<1 the square root has positive imaginary part and the principal acoth has imaginary part −π/2 on the stated lip, giving the same signed factor. For S²=t(t+1), differentiating t^(j−1)S gives [j t^j+(j−1/2)t^(j−1)]/S. This recurrence and I₀=2 asinh(sqrt(t)) integrate the monomial weight on each component.";
  } else return;
  const premises = guards.map((g, i) => ({
    id: "real-hyperbolic-" + i,
    expression: mathExpression(g),
  }));
  return {
    method,
    complexVariable: false,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (JSON.stringify(v) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["real_hyperbolic_reduction"],
          reason:
            "The boundary term or quadratic-root moments differ from the derived primitive.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason,
        artifact: { phase: t },
      };
    },
  };
}
