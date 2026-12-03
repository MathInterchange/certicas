import { SparseRing } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
function is(
  e: Formula,
  h: string,
  n: number,
): e is readonly [string, ...Formula[]] {
  return Array.isArray(e) && e[0] === h && e.length === n + 1;
}
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const neg = (a: Formula): Formula => ["Negate", a];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const square = (a: Formula): Formula => ["Power", a, 2];
const logAbs: Formula = ["Ln", ["Abs", "x"]];

export function logPhase(input: Formula, parameters: readonly string[]) {
  let q = input,
    wave: string | undefined,
    reciprocal = false;
  if (
    Array.isArray(input) &&
    input.length === 2 &&
    ["Sin", "Cos", "Sinh", "Cosh"].includes(input[0])
  ) {
    wave = input[0];
    q = input[1];
  } else if (is(input, "Multiply", 2)) {
    const inverse: Formula = ["Power", "x", -1];
    if (same(input[1], inverse)) {
      reciprocal = true;
      q = input[2];
    } else if (same(input[2], inverse)) {
      reciprocal = true;
      q = input[1];
    }
  }
  // Replace a single real logarithm by an independent polynomial variable.
  // Anything depending on x outside this logarithm fails the polynomial read.
  let dummy = "LogArgument";
  const source = JSON.stringify(input);
  while (parameters.includes(dummy) || source.includes(JSON.stringify(dummy)))
    dummy += "Z";
  let logarithm: Formula | undefined;
  function replace(e: Formula): Formula {
    if (typeof e !== "object") return e;
    const [head, ...args] = e;
    if (head === "Ln" && args.length === 1) {
      if (logarithm === undefined || same(logarithm, e)) {
        logarithm = e;
        return dummy;
      }
      return e;
    }
    return [head, ...args.map(replace)];
  }
  const ring = new SparseRing([dummy, ...parameters], "lex");
  const linear = expand(ring, replace(q));
  if (
    !linear ||
    !logarithm ||
    !is(logarithm, "Ln", 1) ||
    linear.terms.some(([e]) => e[0] > 1)
  )
    return;
  const argument = logarithm[1];
  let exponent: Formula = 1;
  let scale: string | undefined;
  if (argument !== "x") {
    if (!is(argument, "Multiply", 2)) return;
    const power = is(argument[1], "Power", 2) ? argument[1] : argument[2];
    const coefficient = power === argument[1] ? argument[2] : argument[1];
    if (
      !is(power, "Power", 2) ||
      power[1] !== "x" ||
      typeof power[2] !== "string" ||
      !parameters.includes(power[2]) ||
      typeof coefficient !== "string" ||
      !parameters.includes(coefficient)
    )
      return;
    exponent = power[2];
    scale = coefficient;
  }
  const k = differentiateX(linear).mul(expand(ring, exponent)!),
    K = polynomialFormula(k);
  if (K === undefined) return;
  const hyper = wave === "Sinh" || wave === "Cosh";
  const sine = wave === "Sin";
  const companion: Formula = [sine ? "Cos" : "Sin", q];
  const divisor = polynomialFormula(ring.constant(1).add(k.pow(2)));
  if (divisor === undefined) return;
  function expTerm(sign: number): Formula {
    const e: Formula = ["Exp", sign === 1 ? q : neg(q)];
    const denominator = add(1, sign === 1 ? K! : neg(K!));
    return [
      "Which",
      ["Equal", denominator, 0],
      mul(mul("x", e), logAbs),
      "True",
      div(mul("x", e), denominator),
    ];
  }
  function value(): Formula {
    if (hyper)
      return div(
        [wave === "Sinh" ? "Subtract" : "Add", expTerm(1), expTerm(-1)],
        2,
      );
    if (wave)
      return div(
        mul("x", add(input, mul(sine ? neg(K!) : K!, companion))),
        divisor!,
      );
    if (reciprocal)
      return [
        "Which",
        ["Equal", K!, 0],
        mul(q, logAbs),
        "True",
        div(square(q), mul(2, K!)),
      ];
    return mul("x", ["Subtract", q, K!]);
  }
  function assess(candidate: Formula): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      open: [id],
      reason:
        "The derivative or the domain of the logarithmic phase remains open.",
    });
    const coefficientIs = (f: Formula, c: typeof k) =>
      !JSON.stringify(f).includes(JSON.stringify(dummy)) &&
      expand(ring, f)?.equals(c) === true;
    if (hyper) {
      if (
        !is(candidate, "Divide", 2) ||
        candidate[2] !== 2 ||
        !is(candidate[1], wave === "Sinh" ? "Subtract" : "Add", 2)
      )
        return open("hyperbolic_exponential_components");
      for (const [term, sign] of [
        [candidate[1][1], 1],
        [candidate[1][2], -1],
      ] as const) {
        const e: Formula = ["Exp", sign === 1 ? q : neg(q)],
          weight = mul("x", e);
        if (
          !is(term, "Which", 4) ||
          term[3] !== "True" ||
          !is(term[1], "Equal", 2) ||
          term[1][2] !== 0 ||
          !coefficientIs(
            term[1][1],
            ring.constant(1).add(k.scale([BigInt(sign), 1n])),
          ) ||
          !same(term[2], mul(weight, logAbs)) ||
          !is(term[4], "Divide", 2) ||
          !same(term[4][1], weight) ||
          !same(term[4][2], term[1][1])
        )
          return open("resonant_logarithmic_phase");
      }
    } else if (wave) {
      if (
        !is(candidate, "Divide", 2) ||
        !coefficientIs(candidate[2], ring.constant(1).add(k.pow(2))) ||
        !is(candidate[1], "Multiply", 2) ||
        candidate[1][1] !== "x" ||
        !is(candidate[1][2], "Add", 2) ||
        !same(candidate[1][2][1], input) ||
        !is(candidate[1][2][2], "Multiply", 2) ||
        !same(candidate[1][2][2][2], companion) ||
        !coefficientIs(candidate[1][2][2][1], k.scale([sine ? -1n : 1n, 1n]))
      )
        return open("trigonometric_log_derivative");
    } else if (reciprocal) {
      if (
        !is(candidate, "Which", 4) ||
        candidate[3] !== "True" ||
        !is(candidate[1], "Equal", 2) ||
        candidate[1][2] !== 0 ||
        !coefficientIs(candidate[1][1], k) ||
        !same(candidate[2], mul(q, logAbs)) ||
        !is(candidate[4], "Divide", 2) ||
        !same(candidate[4][1], square(q)) ||
        !coefficientIs(candidate[4][2], k.scale([2n, 1n]))
      )
        return open("logarithmic_reciprocal_derivative");
    } else if (
      !is(candidate, "Multiply", 2) ||
      candidate[1] !== "x" ||
      !is(candidate[2], "Subtract", 2) ||
      !same(candidate[2][1], q) ||
      !coefficientIs(candidate[2][2], k)
    )
      return open("logarithm_by_parts");
    const used = [argument === "x" ? "positive-base" : "log-positive"];
    if (scale !== undefined && reciprocal) used.push("nonzero-x");
    // A real logarithm of c*x^n already requires its argument to be
    // positive. All determinations of a nonzero base raised to a real
    // exponent have the same modulus. Taking the logarithm of that
    // modulus removes any dependence on the sign convention for x^n.
    const magnitude =
      scale === undefined
        ? undefined
        : {
            on: ["NotEqual", "x", 0],
            logarithm: ["Ln", argument],
            equals: add(["Ln", ["Abs", scale]], mul(exponent, logAbs)),
            atZero: reciprocal
              ? "excluded by 1/x"
              : "only an admitted zeroth power gives a positive argument; the phase is constant",
          };
    return {
      status: "proven",
      used,
      reason: magnitude
        ? "On either open half-line the positive real logarithm of c xⁿ equals log|c| + n log|x| wherever the source is defined. This follows from |xⁿ| = exp(n log|x|) for every real n and every determination of the power. Thus x times the derivative of the submitted phase is its checked logarithmic slope. Each regular and resonant branch follows by differentiation. An admitted origin forces n=0 and gives a constant phase."
        : "The logarithm is defined on the stated positive argument. Multiplying the phase derivative by x gives its exact constant logarithmic slope. The product and chain rules give the integrand, including each resonant parameter branch. At x=0 an integer power can have a positive logarithm argument only with exponent zero, when the phase is constant.",
      artifact: {
        ...(magnitude && { realLogarithmIdentity: magnitude }),
        phase: q,
        xTimesPhaseDerivative: K,
        reciprocal,
        method: wave ?? "affine logarithm",
      },
    };
  }
  return {
    value,
    assess,
    argument,
    exponent,
    reciprocal,
    phase: q,
    wave,
    logarithmicSlope: K,
  };
}
