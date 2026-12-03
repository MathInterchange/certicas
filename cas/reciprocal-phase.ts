import { monomialDilation } from "./monomial-dilation.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const equal = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function node(
  f: Formula,
  head: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === head && f.length === n + 1;
}
const call = (name: string, f: Formula): Formula => [name, f];
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Divide", a, b];
const flat = (v: Formula, atZero: Formula, otherwise: Formula): Formula =>
  typeof v === "number"
    ? v === 0
      ? atZero
      : otherwise
    : ["Which", ["Equal", v, 0], atZero, "True", otherwise];

export function reciprocalPhase(input: Formula, parameters: readonly string[]) {
  const inverse: Formula = ["Power", "x", -1];
  let wave: Formula;
  if (node(input, "Divide", 2) && input[2] === "x") wave = input[1];
  else if (node(input, "Multiply", 2) && equal(input[2], inverse))
    wave = input[1];
  else if (node(input, "Multiply", 2) && equal(input[1], inverse))
    wave = input[2];
  else return;
  if (
    !Array.isArray(wave) ||
    wave.length !== 2 ||
    !["Sin", "Cos", "Sinh", "Cosh"].includes(wave[0])
  )
    return;
  const [head, phase] = wave;
  const scalar = (f: Formula) =>
    Number.isSafeInteger(f) ||
    (typeof f === "string" && parameters.includes(f));
  const offset = node(phase, "Add", 2) ? phase[1] : 0;
  if (!scalar(offset)) return;
  const term = node(phase, "Add", 2) ? phase[2] : phase;
  let coefficient: Formula = 1,
    exponent: Formula = 1,
    z: Formula = term;
  if (
    node(term, "Divide", 2) &&
    scalar(term[1]) &&
    node(term[2], "Power", 2) &&
    term[2][1] === "x" &&
    Number.isSafeInteger(term[2][2])
  ) {
    coefficient = term[1];
    exponent = -Number(term[2][2]);
  } else {
    let power = term;
    if (node(term, "Multiply", 2) && scalar(term[1])) {
      coefficient = term[1];
      power = term[2];
    }
    if (node(power, "Power", 2) && power[1] === "x" && scalar(power[2]))
      exponent = power[2];
    else if (power !== "x") return;
  }
  const sinh = head === "Sinh" || head === "Cosh";
  const odd = head === "Sin" || head === "Sinh";
  const sine = sinh ? "Sinh" : "Sin",
    cosine = sinh ? "Cosh" : "Cos";
  const oddIntegral = call(sinh ? "SinhIntegral" : "SinIntegral", z);
  // sqrt(z²) selects the positive argument on both real components.
  const evenIntegral = call(sinh ? "CoshIntegral" : "CosIntegral", [
    "Sqrt",
    ["Power", z, 2],
  ]);
  const sinOffset = offset === 0 ? 0 : call(sine, offset);
  const cosOffset = offset === 0 ? 1 : call(cosine, offset);
  const evenCoefficient = odd ? sinOffset : cosOffset;
  const oddCoefficient = odd ? cosOffset : sinOffset;
  const subtract = !odd && !sinh;
  const constant = mul(wave, div(call("Ln", ["Power", "x", 2]), 2));
  const combine = (even: Formula, oddTerm: Formula): Formula => {
    if (evenCoefficient === 0) return oddTerm;
    if (oddCoefficient === 0) return even;
    return [subtract ? "Subtract" : "Add", even, oddTerm];
  };
  const regular = div(
    combine(
      mul(evenCoefficient, evenIntegral),
      mul(oddCoefficient, oddIntegral),
    ),
    exponent,
  );
  const value = () =>
    flat(exponent, constant, flat(coefficient, constant, regular));

  function assess(candidate: Formula, positive: boolean): Verdict {
    const open = (obligation: string): Verdict => ({
      status: "unchecked",
      reason: "A phase derivative or its real power domain remains open.",
      open: [obligation],
    });
    let current = candidate;
    for (const parameter of [exponent, coefficient]) {
      if (typeof parameter === "number") {
        if (parameter === 0) {
          if (!equal(current, constant))
            return open("constant_phase_derivative");
          break;
        }
      } else {
        if (
          !node(current, "Which", 4) ||
          !equal(current[1], ["Equal", parameter, 0]) ||
          !equal(current[2], constant) ||
          current[3] !== "True"
        )
          return open("constant_phase_derivative");
        current = current[4];
      }
    }
    if (exponent !== 0 && coefficient !== 0) {
      if (exponent !== 1) {
        if (!node(current, "Divide", 2) || !equal(current[2], exponent))
          return open("power_chain_factor");
        current = current[1];
      }
      // The two submitted basis terms differentiate to cos(z)/z and
      // sin(z)/z (or their hyperbolic counterparts). Check their actual
      // coefficients, arguments, and the sign required by the addition law.
      const matchTerm = (f: Formula, c: Formula, basis: Formula) =>
        c === 1
          ? equal(f, basis)
          : node(f, "Multiply", 2) && equal(f[1], c) && equal(f[2], basis);
      let ok: boolean;
      if (evenCoefficient === 0)
        ok = matchTerm(current, oddCoefficient, oddIntegral);
      else if (oddCoefficient === 0)
        ok = matchTerm(current, evenCoefficient, evenIntegral);
      else
        ok =
          node(current, subtract ? "Subtract" : "Add", 2) &&
          matchTerm(current[1], evenCoefficient, evenIntegral) &&
          matchTerm(current[2], oddCoefficient, oddIntegral);
      if (!ok) return open("addition_formula_coefficients");
    }
    return {
      status: "proven",
      used: [positive ? "positive-base" : "nonzero-x"],
      reason:
        typeof exponent === "string"
          ? "For positive t and each nonzero x with a real source value, the original monomial satisfies z(tx)=tⁿz(x) on the same determination. Differentiating at t=1 gives x z′=n z. The nonconstant branch has z≠0; the even integral at |z| and the odd integral at z differentiate by the addition law. Both constant-phase branches integrate the original wave times 1/x."
          : "The sine and cosine integral derivatives and the angle addition formula recover the submitted wave. On the nonconstant branch x z′ = n z. Each constant phase multiplies a real logarithmic primitive of 1/x.",
      artifact: {
        ...(typeof exponent === "string" && {
          phaseDilation: monomialDilation(z, exponent, parameters),
        }),
        argument: z,
        exponent,
        coefficient,
        offset,
        additionLaw: head,
      },
    };
  }
  return {
    value,
    assess,
    exponent,
    reciprocal: true,
    method:
      "substitute a monomial in a reciprocal trigonometric or hyperbolic phase",
  };
}
