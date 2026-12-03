import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { plusF as add, timesF as mul, overF as div } from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
export function logAffineForcing(input: F, parameters: readonly string[]) {
  if (!is(input, "Multiply") || input.length !== 3) return;
  const [w, L] = is(input[1], "Power")
    ? [input[1], input[2]]
    : [input[2], input[1]];
  if (
    !is(w, "Power") ||
    w.length !== 3 ||
    !is(L, "Ln") ||
    L.length !== 2 ||
    !is(L[1], "Add") ||
    L[1].length !== 3
  )
    return;
  const R = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => {
      const a = expand(R, f);
      return a && a.terms.every(([v]) => !v[0]);
    };
  const W = w[1],
    m = w[2],
    P = expand(R, W);
  if (!P || P.terms.some(([v]) => v[0] > 1) || !scalar(m)) return;
  const speed = polynomialFormula(coefficientX(P, 1));
  if (!speed) return;
  const [a, term] = scalar(L[1][1]) ? [L[1][1], L[1][2]] : [L[1][2], L[1][1]];
  if (!scalar(a) || !is(term, "Multiply") || term.length !== 3) return;
  const [c, exp] = scalar(term[1]) ? [term[1], term[2]] : [term[2], term[1]];
  if (!scalar(c)) return;
  const guards: F[] = [
    ["Greater", a, 0],
    ["Greater", c, 0],
    ["Greater", ["Re", W], 0],
  ];
  function exponent(f: F): F | undefined {
    if (typeof f !== "object" || (f.length !== 3 && f.length !== 2)) return;
    if (is(f, "Power") && f.length === 3 && scalar(f[2]) && !scalar(f[1])) {
      const g = exponent(f[1]);
      if (g === undefined) return;
      guards.push(["Less", ["Abs", ["Im", g]], "Pi"]);
      return mul(f[2], g);
    }
    const power = is(f, "Power") && f.length === 3;
    if (!power && !(is(f, "Exp") && f.length === 2)) return;
    const h = power ? f[2] : f[1],
      q = expand(R, h);
    if (!q || q.terms.some(([v]) => v[0] > 1)) return;
    if (!power) return h;
    if (!scalar(f[1])) return;
    guards.push(["Greater", f[1], 0]);
    return mul(["Ln", f[1]], h);
  }
  const h = exponent(exp);
  if (h === undefined) return;
  guards.push(["Less", ["Abs", ["Im", h]], div("Pi", 2)]);
  const forcing: F = ["Ln", add(a, mul(c, ["Exp", h]))],
    rate = div(mul(m, speed), W);
  const poles: F = ["List", W],
    cuts: F = ["List", ["List", W, m]],
    value: F = ["TaylorTransport", "x", poles, cuts, forcing, rate, w, "x"];
  guards.push(["RegularWaveChart", "x", poles, cuts, "x"]);
  const premises = guards.map((g, i) => ({
    id: "exponential-log-" + i,
    expression: mathExpression(g),
  }));
  return {
    method:
      "integrate logarithmic forcing by the Taylor recurrence of an affine power",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (JSON.stringify(v) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["logarithmic_forcing_recurrence"],
          reason: "The forcing coefficient, rate or terminal power differs.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The homogeneous equation V′=mW′V/W transports the original affine power. Positivity on the real component and the affine phase strip put the exponential binomial in the right half-plane along the vertical continuation. Its principal logarithm is analytic there. The explicit coefficient recurrence for G′=log(a+c exp(h)) V therefore differentiates to the original input.",
        artifact: { forcing, logarithmicDerivative: rate, terminal: w },
      };
    },
  };
}
