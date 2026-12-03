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
const variable = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(variable));
const pow = (f: F, n: F): F => (n === 0 ? 1 : n === 1 ? f : ["Power", f, n]);
const right = (f: F): F => ["Greater", ["Re", f], 0];
export function logCoordinateMoments(input: F, parameters: readonly string[]) {
  const R = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !variable(f) && !!expand(R, f),
    holes = new Map<string, F>();
  let L: F | undefined,
    p: F = 0,
    B: F = 0,
    arg: F = 0,
    weight: F = 1;
  function read(f: F, s: number): boolean {
    if (
      typeof f === "object" &&
      f.length === 3 &&
      ["Multiply", "Divide"].includes(f[0])
    ) {
      if (f[0] === "Divide" && s < 0)
        holes.set(JSON.stringify(f[2]), ["NotEqual", f[2], 0]);
      return read(f[1], s) && read(f[2], f[0] === "Divide" ? -s : s);
    }
    const v = is(f, "Power") && f.length === 3 ? f[1] : f,
      k = is(f, "Power") && f.length === 3 ? f[2] : 1;
    if (
      is(v, "Add") &&
      v.length === 3 &&
      scalar(v[1]) &&
      is(v[2], "Multiply") &&
      v[2].length === 3 &&
      scalar(v[2][1]) &&
      is(v[2][2], "Ln") &&
      v[2][2].length === 2
    ) {
      if (L !== undefined || !scalar(k)) return false;
      L = v;
      p = mul(s, k);
      B = v[2][1];
      arg = v[2][2][1];
      return true;
    }
    weight = s > 0 ? mul(weight, f) : div(weight, f);
    return true;
  }
  if (!read(input, 1) || L === undefined || !is(arg as F, "Multiply")) return;
  const [_, scale, h] = arg as unknown as readonly [string, F, F];
  if ((arg as unknown as readonly F[]).length !== 3 || !scalar(scale)) return;
  const U = is(h, "Power") && h.length === 3 ? h[1] : h,
    n = is(h, "Power") && h.length === 3 ? h[2] : 1;
  if (!scalar(n)) return;
  const M = mul(B, n),
    guards: F[] = [
      ["Greater", scale, 0],
      ["NotEqual", M, 0],
      right(U),
      ["Less", ["Abs", mul(n, ["Im", ["Ln", U]])], "Pi"],
    ];
  const modes: { k: number; c: F }[] = [];
  if (is(U, "Divide") && U.length === 3) {
    const coeff = (f: F) => {
      const a = expand(R, f);
      return a && a.terms.every(([v]) => v[0] <= 1)
        ? [coefficientX(a, 0), coefficientX(a, 1)]
        : undefined;
    };
    const N = coeff(U[1]),
      D = coeff(U[2]);
    if (!N || !D) return;
    const determinant = polynomialFormula(N[1].mul(D[0]).sub(D[1].mul(N[0])));
    if (!determinant) return;
    const w = rationalFraction(mul(weight, pow(U[1], 2)), R, holes);
    if (!w || !w[1].terms.length) return;
    const d = w[1].terms[0][0][0],
      A = coefficientX(w[0], d),
      C = coefficientX(w[1], d);
    if (!w[0].mul(C).equals(w[1].mul(A))) return;
    const a = polynomialFormula(A),
      c = polynomialFormula(C);
    if (a === undefined || !c) return;
    guards.push(
      ["NotEqual", determinant, 0],
      ["NotEqual", c, 0],
      ["NotEqual", U[2], 0],
    );
    modes.push({ k: -2, c: div(a, mul(c, determinant)) });
  } else if (
    is(U, "Add") &&
    U.length === 3 &&
    scalar(U[1]) &&
    is(U[2], "Divide") &&
    U[2].length === 3 &&
    scalar(U[2][1]) &&
    is(U[2][2], "Sqrt") &&
    U[2][2].length === 2 &&
    U[2][2][1] === "x"
  ) {
    if (
      !is(weight, "Divide") ||
      weight[1] !== 1 ||
      !is(weight[2], "Power") ||
      weight[2].length !== 3 ||
      weight[2][1] !== "x"
    )
      return;
    const s = weight[2][2];
    if (typeof s !== "number" || !Number.isInteger(s) || s < 2 || s > 6) return;
    const d = U[1],
      e = U[2][1],
      q = 2 * s - 3;
    guards.push(right("x"), ["NotEqual", e, 0]);
    let choose = 1;
    for (let k = 0; k <= q; k++) {
      modes.push({
        k,
        c: div(mul(-2 * choose, pow(mul(-1, d), q - k)), pow(e, q + 1)),
      });
      choose = (choose * (q - k)) / (k + 1);
    }
  } else return;
  const o = expand(R, p),
    degree = o && polynomialFormula(o);
  if (degree === undefined) return;
  const minusTwo = degree === -2;
  if (!minusTwo) guards.push(["Greater", p, -1], right(L));
  let value: F = 0;
  for (const { k, c } of modes) {
    const rate = div(k + 1, M),
      z = mul(rate, L),
      exp: F = ["Exp", z];
    let primitive: F;
    if (minusTwo) {
      const u = mul(-1, z);
      guards.push(right(u));
      primitive = sub(mul(-1, div(exp, L)), mul(rate, ["Gamma", 0, u]));
    } else {
      const a = add(p, 1);
      primitive = mul(div(pow(L, a), a), [
        "Hypergeometric1F1",
        a,
        add(a, 1),
        z,
      ]);
    }
    value = add(value, mul(c, mul(div(pow(U, k + 1), mul(M, exp)), primitive)));
  }
  guards.push(...holes.values());
  const premises = guards.map((g, i) => ({
    id: "log-coordinate-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: "integrate Laurent densities in a logarithmic coordinate",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (JSON.stringify(v) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["log_coordinate_laurent_density"],
          reason:
            "The transformed Laurent coefficients or exponential moment differ.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The substitution u gives the recorded Laurent differential by the Möbius determinant or the exact negative-half-power Jacobian and binomial expansion. For L=A+B log(scale·uⁿ), dL=M du/u. Each mode reduces to Lᵖ exp((k+1)L/M), multiplied by a locally constant factor. The Kummer series differentiates termwise for p>−1; order −2 follows by parts and the derivative of the upper incomplete gamma of order zero.",
        artifact: { coordinate: U, logarithm: L, rate: M, modes },
      };
    },
  };
}
