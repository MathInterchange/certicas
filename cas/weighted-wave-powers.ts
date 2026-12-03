import type { Formula as F } from "./logarithmic.ts";
import { logPhase } from "./log-phase.ts";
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
  degree,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const pow = (v: F, n: F): F => (n === 1 ? v : ["Power", v, n]);
const exp = (v: F): F => ["Exp", v];
export function weightedWavePowers(input: F, parameters: readonly string[]) {
  const parts =
    typeof input === "object" && input[0] === "Multiply"
      ? input.slice(1)
      : [input];
  if (parts.length > 2) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  const affine = (f: F) => {
    const a = expand(ring, f);
    if (!a || degree(a) > 1) return;
    const c = polynomialFormula(coefficientX(a, 0)),
      d = polynomialFormula(coefficientX(a, 1));
    if (c !== undefined && d !== undefined) return [c, d] as const;
  };
  for (let i = 0; i < parts.length; i++) {
    const part = parts[i],
      powered = typeof part === "object" && part[0] === "Power",
      wave = powered ? part[1] : part,
      p = powered ? part[2] : 1,
      weight = parts[1 - i] ?? 1;
    if (
      typeof wave !== "object" ||
      wave.length !== 2 ||
      !["Sin", "Cos", "Sinh", "Cosh"].includes(wave[0]) ||
      !scalar(p)
    )
      continue;
    const angle = wave[1],
      hyper = wave[0].endsWith("h"),
      odd = wave[0] === "Sin" || wave[0] === "Sinh",
      log = logPhase(wave, parameters);
    const guards: F[] = [];
    let value: F, method: string, reason: string;
    if (log && powered) {
      let m: F = 0;
      if (weight !== 1) {
        if (
          typeof weight !== "object" ||
          weight[0] !== "Power" ||
          !scalar(weight[2])
        )
          continue;
        const W = affine(weight[1]);
        if (!W || W[0] !== 0) continue;
        guards.push(["Greater", W[1], 0]);
        m = weight[2];
      }
      if (typeof p === "number" && (!Number.isSafeInteger(p) || p < 0))
        continue;
      if (typeof p !== "number")
        guards.push(["Element", p, "Integers"], ["GreaterEqual", p, 0]);
      guards.push(
        ["Greater", ["Re", "x"], 0],
        ["Greater", ["Re", log.argument], 0],
      );
      let j = "harmonicIndex";
      while (parameters.includes(j)) j += "A";
      const h = mul(hyper ? 1 : "ImaginaryUnit", sub(p, mul(2, j)));
      const den = add(add(1, m), mul(h, log.logarithmicSlope));
      const resonant: F = [
        "Which",
        ["Equal", den, 0],
        ["Ln", "x"],
        "True",
        div(1, den),
      ];
      const multiplier = mul(["Binomial", p, j], odd ? pow(-1, j) : 1);
      const term = mul(mul(multiplier, exp(mul(h, angle))), resonant);
      value = mul(
        div(
          mul("x", weight),
          pow(!hyper && odd ? mul(2, "ImaginaryUnit") : 2, p),
        ),
        ["Sum", term, ["Limits", j, 0, p]],
      );
      method = "expand integer wave powers in a logarithmic phase";
      reason =
        "The binomial expansion of the two exponential waves gives the finite sum. For each harmonic, x times the derivative of the original phase is constant K. The Euler derivative of x times the weight and harmonic has multiplier 1+m+hK. At a zero multiplier that product is constant, and multiplying by log x gives its primitive.";
    } else {
      const uv = affine(angle);
      if (!hyper || !uv || uv[1] === 0 || typeof weight !== "object") continue;
      let rate: F, initial: F;
      if (weight[0] === "Exp") {
        const w = affine(weight[1]);
        if (!w) continue;
        rate = w[1];
        initial = exp(w[0]);
      } else if (weight[0] === "Power" && scalar(weight[1])) {
        const w = affine(weight[2]);
        if (!w) continue;
        guards.push(["Greater", weight[1], 0]);
        rate = mul(w[1], ["Ln", weight[1]]);
        initial = pow(weight[1], w[0]);
      } else continue;
      if (p === 1) {
        const harmonic = (sign: number): F => {
          const a = add(rate, mul(sign, uv[1]));
          return mul(exp(mul(sign, uv[0])), [
            "Which",
            ["Equal", a, 0],
            "x",
            "True",
            div(exp(mul(a, "x")), a),
          ]);
        };
        value = mul(
          div(initial, 2),
          add(harmonic(1), mul(odd ? -1 : 1, harmonic(-1))),
        );
        method = "integrate both exponential harmonics with their resonances";
        reason =
          "Expanding the hyperbolic function gives two exponentials. Dividing by each rate integrates the regular term; at zero rate its primitive is x times its constant coefficient.";
      } else {
        const nu = div(rate, uv[1]),
          t = exp(mul(-2, angle)),
          h = mul(div(-1, 2), add(nu, p));
        const sign = odd ? -1 : 1,
          anchor: F = ["Divide", 1, 2];
        const v: F = add(1, mul(sign, t));
        guards.push(
          ["NotEqual", uv[1], 0],
          ["Less", ["Abs", mul(2, ["Im", angle])], div("Pi", 2)],
          ["Greater", ["Re", v], 0],
          ["Less", ["Abs", ["Im", add(angle, ["Ln", v])]], "Pi"],
        );
        const moment: F = [
          "PolynomialLauricellaMoment",
          ["List", ["List", 0, 1], ["List", 1, sign]],
          ["List", sub(h, 1), p],
          ["List"],
          anchor,
          t,
        ];
        value = mul(
          div(
            mul(initial, exp(mul(-1, mul(nu, uv[0])))),
            mul(mul(-2, uv[1]), pow(2, p)),
          ),
          mul(sub(t, anchor), moment),
        );
        method = "integrate a hyperbolic power in its exponential coordinate";
        reason =
          "With t=exp(−2θ), the wave equals exp(θ)(1±t)/2. The winding guard permits splitting the principal power. The exponential weight and Jacobian leave t^(−(rate/θ′+p)/2−1)(1±t)^p. The right half-planes of both affine factors on the anchored segment give Euler’s moment, whose endpoint derivative restores the original differential.";
      }
    }
    const premises = guards.map((g, i) => ({
      id: "wave-power-" + i,
      expression: mathExpression(g),
    }));
    return {
      method,
      complexVariable: true,
      premises,
      value: () => structuredClone(value),
      assess(v: F): Verdict {
        return JSON.stringify(v) === JSON.stringify(value)
          ? {
              status: "proven",
              used: premises.map((v) => v.id),
              reason,
              artifact: { phase: angle, power: p, weight },
            }
          : {
              status: "unchecked",
              open: ["weighted_harmonic_identity"],
              reason:
                "The submitted phase, power, or resonance differs from the checked formula.",
            };
      },
    };
  }
}
