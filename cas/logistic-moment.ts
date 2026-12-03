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
const pos = (v: F): F => ["Greater", v, 0],
  same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
export function logisticMoment(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  const factors: F[] = [];
  function collect(v: F) {
    if (typeof v === "object" && v[0] === "Multiply" && v.length === 3) {
      collect(v[1]);
      collect(v[2]);
    } else factors.push(v);
  }
  collect(input);
  const strip = (f: F, op: string): [F, F] | undefined => {
    if (typeof f === "object" && f[0] === op && f.length === 3) {
      if (scalar(f[1])) return [f[1], f[2]];
      if (scalar(f[2])) return [f[2], f[1]];
    }
  };
  for (const [i, f] of factors.entries()) {
    if (
      typeof f !== "object" ||
      f[0] !== "Power" ||
      typeof f[2] !== "number" ||
      !Number.isSafeInteger(f[2]) ||
      Math.abs(f[2]) > 12 ||
      !f[2]
    )
      continue;
    const q = f[2],
      sum = strip(f[1], "Add");
    if (!sum) continue;
    const [a, term] = sum,
      [b, E] = strip(term, "Multiply") ?? [1, term];
    if (typeof E !== "object" || E[0] !== "Power" || E.length !== 3) continue;
    const nested = scalar(E[2]),
      P = nested ? E[1] : E,
      n = nested ? E[2] : 1;
    if (
      typeof P !== "object" ||
      P[0] !== "Power" ||
      !scalar(P[1]) ||
      !hasX(P[2])
    )
      continue;
    const phase = expand(ring, P[2]),
      log: F = ["Ln", P[1]];
    if (!phase || phase.terms.some(([v]) => v[0] > 1)) continue;
    const off = polynomialFormula(coefficientX(phase, 0)),
      slope = polynomialFormula(coefficientX(phase, 1));
    if (off === undefined || !slope) continue;
    let j = 0,
      m: F = 0,
      W: F = 1,
      admitted = true;
    for (const [u, g] of factors.entries()) {
      if (u === i) continue;
      if (same(g, E)) {
        j++;
        continue;
      }
      if (
        W !== 1 ||
        typeof g !== "object" ||
        g[0] !== "Power" ||
        !scalar(g[2])
      ) {
        admitted = false;
        break;
      }
      W = g[1];
      m = g[2];
    }
    const weight = expand(ring, W);
    if (!admitted || !weight || weight.terms.some(([v]) => v[0] > 1)) continue;
    const c = polynomialFormula(coefficientX(weight, 0)),
      d = polynomialFormula(coefficientX(weight, 1));
    if (c === undefined || d === undefined) continue;
    const A = mul(n, mul(log, off)),
      B = mul(n, mul(log, slope)),
      w: F = ["Exp", mul(B, "x")],
      at: F = ["Exp", A],
      D = mul(b, at);
    const conditions: F[] = [pos(P[1]), ["NotEqual", B, 0]];
    if (nested)
      conditions.push(["Less", ["Abs", ["Im", mul(log, P[2])]], "Pi"]);
    let value: F;
    if (
      q >= 0 &&
      typeof m === "number" &&
      Number.isInteger(m) &&
      m >= 0 &&
      m <= 16
    ) {
      let result: F = 0,
        C = 1;
      for (let k = 0; k <= q; k++) {
        const lambda = mul(k + j, B);
        let v: F = lambda === 0 ? 0 : div(1, lambda);
        if (lambda === 0) {
          v =
            typeof d === "number" && d === 0
              ? mul(pow(c, m), "x")
              : [
                  "Which",
                  ["Equal", d, 0],
                  mul(pow(c, m), "x"),
                  "True",
                  div(pow(W, m + 1), mul(m + 1, d)),
                ];
        } else {
          for (let l = 1; l <= m; l++)
            v = div(sub(pow(W, l), mul(mul(l, d), v)), lambda);
          v = mul(v, ["Exp", mul(lambda, "x")]);
        }
        result = add(
          result,
          mul(
            mul(C, mul(pow(a, q - k), pow(b, k))),
            mul(["Exp", mul(k + j, A)], v),
          ),
        );
        C = (C * (q - k)) / (k + 1);
      }
      value = result;
    } else {
      const k = div(d, B);
      conditions.push(
        pos(D),
        pos(c),
        pos(["Re", W]),
        ["Greater", m, -1],
        ["Less", ["Abs", ["Im", mul(B, "x")]], ["Divide", "Pi", 2]],
        ["Less", ["Abs", div(a, D)], 1],
        ["Less", ["Abs", div(a, mul(D, w))], 1],
      );
      if (q < 0) conditions.push(["NotEqual", f[1], 0]);
      value = div(
        mul(pow(at, j), [
          "BinomialKummerMoment",
          c,
          k,
          q + j - 1,
          D,
          a,
          -1,
          q,
          m,
          w,
        ]),
        B,
      );
      // The inner coordinate assumes nonzero logarithmic slope.
      conditions.push(["NotEqual", d, 0]);
    }
    const premises = conditions.map((g, i) => ({
      id: "exponential-binomial-" + i,
      expression: mathExpression(g),
    }));
    return {
      method: "integrate a binomial in one affine exponential",
      complexVariable: true,
      premises,
      value: () => structuredClone(value),
      assess(v: F): Verdict {
        if (!same(v, value))
          return {
            status: "unchecked",
            open: ["exponential_binomial_coordinate"],
            reason:
              "The submitted exponential coordinate, expansion or Jacobian differs.",
          };
        return {
          status: "proven",
          used: premises.map((v) => v.id),
          reason:
            "The principal powers on the declared strip give E=exp(A+Bx). Literal nonnegative binomial and polynomial degrees expand into a finite sum of exponential moments by parts. In the regular reciprocal chart put w=exp(Bx); dx=dw/(Bw), the affine weight becomes c+(d/B)log(w), and the binomial becomes w^q(D+a/w)^q. Its convergent logarithmic moment differentiates to the input.",
          artifact: {
            phase: P[2],
            exponentialScale: A,
            exponentialRate: B,
            binomialDegree: q,
            weight: W,
          },
        };
      },
    };
  }
}
