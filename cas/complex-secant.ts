// Rationalize half-integer products of sec(theta) and 1+i*tan(theta).
import type { Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import type { Verdict } from "./trace.ts";

type F = Formula;
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const node = (a: F, h: string, n: number): a is readonly [string, ...F[]] =>
  Array.isArray(a) && a[0] === h && a.length === n + 1;
const mul = (a: F, b: F): F => ["Multiply", a, b];
const div = (a: F, b: F): F => ["Divide", a, b];
const pow = (a: F, b: number): F => ["Power", a, b];
const add = (a: F, b: F): F => ["Add", a, b];
const offCut = (a: F): F => [
  "Or",
  ["Greater", ["Re", a], 0],
  ["NotEqual", ["Im", a], 0],
];

export function complexSecant(input: F, params: readonly string[]) {
  const product = node(input, "Multiply", 2);
  if (!product && !node(input, "Divide", 2)) return;
  const weight = product ? input[1] : input[2],
    power = product ? input[2] : input[1];
  if (
    !(product
      ? node(weight, "Sqrt", 1)
      : node(weight, "Power", 2) && same(weight[2], div(3, 2))) ||
    !Array.isArray(weight) ||
    !node(power, "Power", 2) ||
    !same(power[2], div(product ? 3 : 5, 2))
  )
    return;
  const w = weight[1],
    B = power[1];
  if (!node(w, "Multiply", 2) || !node(w[2], "Sec", 1) || !node(B, "Add", 2))
    return;
  const [a, e, phase] = [B[1], w[1], w[2][1]];
  if (!same(B[2], mul(mul("ImaginaryUnit", a), ["Tan", phase]))) return;
  const ring = new SparseRing(["x", ...params], "lex");
  const sourcePhase = expand(ring, phase);
  if (!sourcePhase || sourcePhase.terms.some(([exp]) => exp[0] > 1)) return;
  if (
    ![a, e].every((v) => expand(ring, v)?.terms.every(([exp]) => exp[0] === 0))
  )
    return;
  const speed = polynomialFormula(coefficientX(sourcePhase, 1));
  if (speed === undefined) return;
  const u: F = ["Exp", div(mul("ImaginaryUnit", phase), 2)],
    denominator = add(pow(u, 4), 1);
  // D² is proportional to the squared original expression. Keeping the
  // original principal powers in f/D retains the correct local square root.
  const D = div(pow(u, 7), product ? pow(denominator, 2) : denominator);
  const cuts: F[] = [
    offCut(B),
    ["Or", ["And", ["Element", "x", "Reals"], ["NotEqual", w, 0]], offCut(w)],
  ];
  let primitive: F = product ? 0 : div(pow(u, 3), 3);
  for (const k of [1, 3, 5, 7]) {
    const root: F = ["Exp", div(mul("ImaginaryUnit", mul(k, "Pi")), 4)];
    const difference: F = ["Subtract", u, root];
    cuts.push(offCut(difference));
    const residue = product ? div(3, mul(16, root)) : div(pow(root, 3), 4);
    primitive = add(primitive, mul(residue, ["Ln", difference]));
    if (product)
      primitive = ["Subtract", primitive, div(1, mul(16, difference))];
  }
  const moving = mul(
    div(input, D),
    mul(div(2, mul("ImaginaryUnit", speed)), primitive),
  );
  const value: F = [
    "Which",
    ["Equal", speed, 0],
    mul("x", input),
    "True",
    moving,
  ];
  const premises = [
    {
      id: "regular-secant-chart",
      expression: mathExpression([
        "And",
        ["NotEqual", a, 0],
        ["NotEqual", e, 0],
        ["NotEqual", ["Cos", phase], 0],
        ...cuts,
      ]),
    },
  ];
  return {
    method: "half-angle exponential and exact partial fractions",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      if (!same(candidate, value))
        return {
          status: "unchecked",
          open: ["quartic_partial_fractions"],
          reason:
            "The submitted residues or the principal branch multiplier differ.",
        };
      return {
        status: "proven",
        used: ["regular-secant-chart"],
        reason:
          "With u=exp(iθ/2), sec θ=2u²/(u⁴+1) and 1+i tan θ=2u⁴/(u⁴+1). The squared input divided by D² is independent of u, so its nonzero branch factor is locally constant. The four partial fractions differentiate to the rational differential in u. At zero speed the input is constant.",
        artifact: {
          coordinate: u,
          branchMultiplier: div(input, D),
          denominatorPower: product ? 2 : 1,
          partialFractions: primitive,
        },
      };
    },
  };
}
