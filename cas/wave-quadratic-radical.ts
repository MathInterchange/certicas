// Transport a quadratic Euler moment through an affine circular or hyperbolic wave.
import type { Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { quadraticRadical } from "./quadratic-radical.ts";
import { SparseRing } from "./sparse.ts";
import { pullCoordinate, pushCoordinate } from "./trig-substitution.ts";
import type { Verdict } from "./trace.ts";

export function waveQuadraticRadical(
  input: Formula,
  params: readonly string[],
) {
  if (typeof input !== "object" || input[0] !== "Divide" || input.length !== 3)
    return;
  const [, numerator, denominator] = input;
  if (
    typeof denominator !== "object" ||
    denominator[0] !== "Sqrt" ||
    denominator.length !== 2
  )
    return;
  const powered = typeof numerator === "object" && numerator[0] === "Power";
  const wave = powered ? numerator[1] : numerator;
  const exponent = powered ? numerator[2] : 1;
  if (
    typeof wave !== "object" ||
    wave.length !== 2 ||
    typeof exponent !== "number" ||
    !Number.isInteger(exponent) ||
    exponent < 1 ||
    exponent > 9 ||
    exponent % 2 !== 1
  )
    return;
  const [head, phase] = wave;
  if (!["Sin", "Cos", "Tan", "Cot", "Sinh", "Cosh"].includes(head)) return;
  const ring = new SparseRing(["x", ...params], "lex");
  const phasePoly = expand(ring, phase);
  const arg = pullCoordinate(denominator[1], wave);
  if (
    !phasePoly ||
    phasePoly.terms.some(([e]) => e[0] > 1) ||
    arg === undefined
  )
    return;
  const speed = polynomialFormula(coefficientX(phasePoly, 1));
  const Q = expand(ring, arg);
  if (speed === undefined || !Q || Q.terms.some(([e]) => e[0] % 2 !== 0))
    return;
  const z = ring.generator("x"),
    one = ring.constant(1);
  const transverseHead: Record<string, string> = {
    Sin: "Cos",
    Cos: "Sin",
    Sinh: "Cosh",
    Cosh: "Sinh",
    Tan: "Cos",
    Cot: "Sin",
  };
  const transverse: Formula = [transverseHead[head], phase];
  const tangent = head === "Tan" || head === "Cot";
  let coordinate: Formula = transverse;
  let square = one.sub(z.pow(2));
  if (head === "Sinh") square = z.pow(2).sub(one);
  if (head === "Cosh") square = one.add(z.pow(2));
  let transformed, amplitude;
  let jacobian: Formula = head === "Sin" ? ["Negate", speed] : speed;
  if (tangent) {
    // z=1/(1+w²), z²Q(w)=a z²+b z(1-z)+c(1-z)².
    if (exponent !== 1 || Q.terms.some(([e]) => e[0] > 4)) return;
    coordinate = ["Power", transverse, 2];
    const other = one.sub(z);
    transformed = coefficientX(Q, 0)
      .mul(z.pow(2))
      .add(coefficientX(Q, 2).mul(z).mul(other))
      .add(coefficientX(Q, 4).mul(other.pow(2)));
    amplitude = one;
    jacobian = ["Multiply", head === "Tan" ? -2 : 2, speed];
  } else {
    if (Q.terms.some(([e]) => e[0] > 2)) return;
    transformed = coefficientX(Q, 0).add(coefficientX(Q, 2).mul(square));
    amplitude = square.pow((exponent - 1) / 2);
  }
  const q = polynomialFormula(transformed),
    p = polynomialFormula(amplitude);
  if (q === undefined || p === undefined) return;
  const inner = quadraticRadical(["Divide", p, ["Sqrt", q]], params);
  if (!inner) return;
  const proposal = inner.value();
  const pullback: Formula = [
    "Divide",
    pushCoordinate(proposal, coordinate),
    jacobian,
  ];
  // This factor squares to one and is locally constant on each branch.
  const transformedQ = pushCoordinate(q, coordinate);
  const moving: Formula = tangent
    ? [
        "Multiply",
        pullback,
        [
          "Divide",
          ["Sqrt", transformedQ],
          ["Multiply", coordinate, denominator],
        ],
      ]
    : pullback;
  const value: Formula =
    typeof speed === "number" && speed !== 0
      ? moving
      : [
          "Which",
          ["Equal", speed, 0],
          ["Multiply", "x", input],
          "True",
          moving,
        ];
  const premises = [
    {
      id: "positive-wave-radicand",
      expression: mathExpression(["Greater", denominator[1], 0]),
    },
  ];
  if (tangent) {
    const { leading, discriminant, logArgument } = inner.principalEuler;
    const offCut = (v: Formula): Formula => [
      "Or",
      ["Greater", ["Re", v], 0],
      ["NotEqual", ["Im", v], 0],
    ];
    premises[0] = {
      id: "principal-wave-chart",
      expression: mathExpression([
        "Or",
        ["And", ["Element", "x", "Reals"], ["Greater", denominator[1], 0]],
        [
          "And",
          ["Greater", leading, 0],
          ["NotEqual", discriminant, 0],
          offCut(denominator[1]),
          offCut(transformedQ),
          offCut(pushCoordinate(logArgument, coordinate)),
        ],
      ]),
    };
    premises.push({
      id: "wave-defined",
      expression: mathExpression(["NotEqual", transverse, 0]),
    });
  }
  return {
    complexVariable: tangent,
    method: "quadratic radical in a complementary wave coordinate",
    premises,
    value: () => structuredClone(value),
    assess(candidate: Formula): Verdict {
      const innerProof = inner.assess(proposal);
      if (
        JSON.stringify(candidate) !== JSON.stringify(value) ||
        innerProof.status !== "proven"
      )
        return {
          status: "unchecked",
          open: ["wave_quadratic_chain_rule"],
          reason:
            "The submitted composition has an open Euler moment or chain factor.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason: tangent
          ? "The signed derivative of z=1/(1+w²) supplies the numerator. The quotient √(z²Q)/(z√Q) squares to one, is locally constant off the specified cuts, and equals one on the real source domain. For a positive leading coefficient and nonzero discriminant the inner principal logarithm differentiates to the Euler moment there. At zero speed the source is constant."
          : "One wave factor supplies the derivative of the complementary coordinate. The circle or hyperbola identity replaces every remaining even power, and the quadratic Euler certificate differentiates the transformed moment on its positive radicand. The zero-speed specialization integrates the constant source.",
        artifact: {
          coordinate,
          radicand: q,
          amplitude: p,
          jacobian,
          innerCertificate: innerProof.artifact,
          constants: "independent on each connected source interval",
        },
      };
    },
  };
}
