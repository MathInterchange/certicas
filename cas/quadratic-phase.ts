import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function is(
  f: Formula,
  head: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === head && f.length === n + 1;
}
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const flat = (a: Formula): Formula => ["Equal", a, 0];

export function quadraticCoefficients(
  phase: Formula,
  parameters: readonly string[],
) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    q = expand(ring, phase);
  if (!q || q.terms.some(([v]) => v[0] > 2)) return;
  const a = coefficientX(q, 2),
    b = coefficientX(q, 1),
    c = coefficientX(q, 0);
  const A = polynomialFormula(a),
    B = polynomialFormula(b);
  if (A === undefined || B === undefined) return;
  const d = a.mul(c).scale([4n, 1n]).sub(b.pow(2));
  const D = polynomialFormula(d);
  if (D === undefined) return;
  function verifyVertex(
    shift: Formula,
    offset: Formula,
  ): "parameters" | "identity" | undefined {
    const u = expand(ring, shift),
      v = expand(ring, offset);
    if (!u || !v || [u, v].some((p) => p.terms.some(([e]) => e[0] !== 0)))
      return "parameters";
    const lhs = a.mul(ring.generator("x")).scale([2n, 1n]).add(u).pow(2).add(v);
    if (!lhs.equals(a.mul(q!).scale([4n, 1n]))) return "identity";
  }
  return { ring, q, a, b, A, B, D, verifyVertex };
}
export function quadraticPhase(input: Formula, parameters: readonly string[]) {
  if (!is(input, "Sin", 1) && !is(input, "Cos", 1)) return;
  const wave = input[0],
    phase = input[1],
    sine = wave === "Sin";
  const data = quadraticCoefficients(phase, parameters);
  if (!data) return;
  const { a, b, A, B, D, verifyVertex } = data;
  if (!a.terms.length && (!parameters.length || !b.terms.length)) return;
  const other = sine ? "Cos" : "Sin";
  const affineWave: Formula = [other, phase];
  const affine: Formula = [
    "Which",
    flat(B),
    mul("x", input),
    "True",
    div(sine ? ["Negate", affineWave] : affineWave, B),
  ];
  const abs: Formula = ["Abs", A],
    sign = div(A, abs);
  const scale: Formula = ["Sqrt", div(mul(2, abs), "Pi")];
  const z = mul(scale, ["Add", "x", div(B, mul(2, A))]);
  const offset = div(D, mul(4, A));
  function value(): Formula {
    if (!a.terms.length) return affine;
    const fc = mul([wave, offset], ["FresnelC", z]),
      fs = mul(mul(sign, [other, offset]), ["FresnelS", z]);
    return [
      "Which",
      flat(A!),
      affine,
      "True",
      div([sine ? "Add" : "Subtract", fc, fs], scale),
    ];
  }
  function assess(candidate: Formula): Verdict {
    const open = (obligation: string): Verdict => ({
      status: "unchecked",
      reason:
        "The submitted primitive has an unresolved phase or parameter branch.",
      open: [obligation],
    });
    const quadratic = a.terms.length > 0;
    if (!is(candidate, "Which", 4) || candidate[3] !== "True")
      return open("parameter_branches");
    if (quadratic && !same(candidate[1], flat(A!)))
      return open("quadratic_coefficient_zero");
    const linear = quadratic ? candidate[2] : candidate;
    if (
      !is(linear, "Which", 4) ||
      !same(linear[1], flat(B!)) ||
      linear[3] !== "True" ||
      !same(linear[2], mul("x", input)) ||
      !is(linear[4], "Divide", 2) ||
      !same(linear[4][2], B!)
    )
      return open("linear_and_constant_phases");
    const numer = linear[4][1];
    const trig =
      sine && is(numer, "Negate", 1) ? numer[1] : sine ? undefined : numer;
    if (trig === undefined || !is(trig, other, 1) || !same(trig[1], phase))
      return open("affine_trigonometric_derivative");
    if (quadratic) {
      const nonflat = candidate[4];
      if (
        !is(nonflat, "Divide", 2) ||
        !same(nonflat[2], scale) ||
        !is(nonflat[1], sine ? "Add" : "Subtract", 2)
      )
        return open("fresnel_chain_rule");
      const [, fc, fs] = nonflat[1];
      if (
        !is(fc, "Multiply", 2) ||
        !is(fc[1], wave, 1) ||
        !is(fc[2], "FresnelC", 1) ||
        !is(fs, "Multiply", 2) ||
        !is(fs[1], "Multiply", 2) ||
        !same(fs[1][1], sign) ||
        !is(fs[1][2], other, 1) ||
        !same(fc[1][1], fs[1][2][1]) ||
        !is(fs[2], "FresnelS", 1) ||
        !same(fc[2][1], fs[2][1])
      )
        return open("angle_addition_coefficients");
      const delta = fc[1][1],
        argument = fc[2][1];
      if (
        !is(delta, "Divide", 2) ||
        !same(delta[2], mul(4, A!)) ||
        !is(argument, "Multiply", 2) ||
        !same(argument[1], scale) ||
        !is(argument[2], "Add", 2) ||
        argument[2][1] !== "x"
      )
        return open("fresnel_phase");
      const shift = argument[2][2];
      if (!is(shift, "Divide", 2) || !same(shift[2], mul(2, A!)))
        return open("phase_shift");
      const failure = verifyVertex(shift[1], delta[1]);
      if (failure)
        return open(
          failure === "parameters"
            ? "constant_phase_parameters"
            : "completed_square_identity",
        );
    }
    return {
      status: "proven",
      reason: quadratic
        ? "The normalized Fresnel derivatives and angle addition recover the quadratic phase by an exact polynomial identity. At zero curvature the affine and constant branches give the input directly."
        : "An affine phase integrates a constant at zero slope. Elsewhere the trigonometric chain rule cancels the nonzero slope.",
      artifact: {
        wave,
        quadraticCoefficient: A,
        linearCoefficient: B,
        variable: "x",
        ...(quadratic
          ? {
              fresnelNormalization: "C'(z)=cos(pi z^2/2), S'(z)=sin(pi z^2/2)",
              identity:
                "(2 A x + shiftNumerator)^2 + offsetNumerator = 4 A phase",
            }
          : {}),
      },
    };
  }
  return {
    curvature: a,
    linear: b,
    value,
    assess,
    method: "differentiate on each real phase-coefficient branch",
  };
}
