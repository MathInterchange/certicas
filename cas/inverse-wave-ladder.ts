// Repeated primitives of an inverse angle in an exponential coordinate.
import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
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
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";

const I: F = "ImaginaryUnit";
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
const pow = (u: F, k: F): F => (k === 0 ? 1 : k === 1 ? u : ["Power", u, k]);
const cut = (z: F): F => [
  "Or",
  ["NotEqual", ["Im", z], 0],
  ["Less", ["Re", z], 1],
];

export function inverseWaveLadder(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    affine = (u: F) => {
      const P = expand(ring, u);
      if (!P || P.terms.some(([v]) => v[0] > 1)) return;
      return polynomialFormula(coefficientX(P, 1));
    };
  const parts =
    is(input, "Multiply") && input.length === 3 ? input.slice(1) : [input];
  const index = parts.findIndex((f) => is(f, "Arctan") || is(f, "Arctanh"));
  if (index < 0) return;
  const A = parts[index];
  if (typeof A !== "object" || A.length !== 2) return;
  const h = A[1];
  if (typeof h !== "object" || h.length !== 2) return;
  const circular = is(h, "Tan") && is(A, "Arctanh"),
    positive = is(h, "Coth") && is(A, "Arctan");
  if (!circular && !positive && !(is(h, "Tanh") && is(A, "Arctan"))) return;
  const phase = h[1],
    b = affine(phase);
  if (b === undefined || b === 0) return;
  const guards: F[] = [["NotEqual", b, 0]];
  let W: F = "x",
    m: F = 0,
    g: F = 1;
  if (parts.length === 2) {
    const w = parts[1 - index];
    if (!is(w, "Power") || w.length !== 3 || affine(w[2]) !== 0) return;
    const slope = affine(w[1]);
    if (slope === undefined || slope === 0) return;
    W = w[1];
    m = w[2];
    g = slope;
    guards.push(
      ["NotEqual", g, 0],
      ["Element", m, "Integers"],
      ["GreaterEqual", m, 0],
    );
  }
  const lambda = mul(circular ? mul(2, I) : -2, b),
    z: F = ["Exp", mul(circular ? mul(2, I) : -2, phase)],
    u = mul(I, z),
    v = mul(-1, u);
  guards.push(cut(u), cut(v));
  if (circular)
    guards.push(
      ["NotEqual", ["Cos", phase], 0],
      ["Or", ["NotEqual", ["Im", h], 0], ["Less", ["Abs", ["Re", h]], 1]],
    );
  else
    guards.push(
      ["NotEqual", [positive ? "Sinh" : "Cosh", phase], 0],
      ["Or", ["NotEqual", ["Re", h], 0], ["Less", ["Abs", ["Im", h]], 1]],
    );
  const scale = div(circular ? div(1, I) : positive ? 1 : -1, mul(2, I));
  const C = (k: F): F =>
    mul(
      scale,
      div(
        k === 0
          ? sub(["Ln", sub(1, v)], ["Ln", sub(1, u)])
          : sub(["PolyLog", add(1, k), u], ["PolyLog", add(1, k), v]),
        pow(lambda, k),
      ),
    );
  // A−C(0) is constant on each retained component, including different principal sheets.
  const constant = mul(div(pow(W, add(m, 1)), mul(g, add(m, 1))), sub(A, C(0)));
  let sum: F;
  if (m === 0) sum = C(1);
  else {
    let j = "ladderIndex";
    while (parameters.includes(j)) j += "A";
    const k = sub(m, j),
      coefficient = mul(
        pow(mul(-1, g), j),
        div(["Factorial", m], ["Factorial", k]),
      );
    sum = [
      "Sum",
      mul(mul(coefficient, pow(W, k)), C(add(j, 1))),
      ["Limits", j, 0, m],
    ];
  }
  const value = add(constant, sum),
    premises = guards.map((q, i) => ({
      id: "inverse-ladder-" + i,
      expression: mathExpression(q),
    }));
  return {
    method:
      "integrate polynomially weighted inverse angles by a polylogarithm ladder",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["polylog_ladder_coefficients_and_branch_constant"],
          reason: "The submitted ladder or component constant differs.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "In the exponential coordinate z the difference of the two order-one polylogarithms gives a multiple of atan(z). Its derivative is the derivative of the submitted inverse angle on each stated sheet, so their difference is locally constant. Successive orders divided by the exponential rate are repeated primitives. Integration by parts terminates at the declared nonnegative integer degree.",
        artifact: {
          phase,
          rate: lambda,
          weight: W,
          degree: m,
          componentConstant: sub(A, C(0)),
        },
      };
    },
  };
}
