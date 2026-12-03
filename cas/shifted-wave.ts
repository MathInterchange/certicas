// Taylor moments of an affine real power times a wave with quadratic phase.
import { type Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const binary = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const add = (a: Formula, b: Formula) =>
  a === 0 ? b : b === 0 ? a : binary("Add", a, b);
const mul = (a: Formula, b: Formula) =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : binary("Multiply", a, b);
const div = (a: Formula, b: Formula) => (b === 1 ? a : binary("Divide", a, b));
const sub = (a: Formula, b: Formula) =>
  b === 0 ? a : binary("Subtract", a, b);
const pow = (a: Formula, b: Formula) => binary("Power", a, b);
const choose = (v: Formula, yes: Formula, no: Formula): Formula => [
  "Which",
  ["Equal", v, 0],
  yes,
  "True",
  no,
];
const heads = ["Sin", "Cos", "Sinh", "Cosh"];
const wave = (v: Formula) =>
  typeof v === "object" && v.length === 2 && heads.includes(v[0]);
const product = (f: Formula) =>
  typeof f === "object" && f.length === 3 && f[0] === "Multiply";
export function shiftedWave(
  input: Formula,
  parameters: readonly string[],
  regularCenter = false,
) {
  if (
    typeof input !== "object" ||
    input.length !== 3 ||
    parameters.some((p) => ["True", "PositiveInfinity"].includes(p))
  )
    return;
  let amplitude: Formula, oscillator: Formula, base: Formula, m: Formula;
  if (product(input)) {
    [amplitude, oscillator] = wave(input[1])
      ? [input[2], input[1]]
      : [input[1], input[2]];
    if (
      typeof amplitude === "object" &&
      amplitude[0] === "Power" &&
      amplitude.length === 3
    ) {
      [, base, m] = amplitude;
    } else {
      base = amplitude;
      m = 1;
    }
  } else if (input[0] === "Divide" && wave(input[1])) {
    oscillator = input[1];
    amplitude = div(1, input[2]);
    if (
      typeof input[2] === "object" &&
      input[2][0] === "Power" &&
      input[2].length === 3 &&
      typeof input[2][2] === "number"
    ) {
      base = input[2][1];
      m = -input[2][2];
    } else {
      base = input[2];
      m = -1;
    }
  } else return;
  if (typeof oscillator !== "object" || !wave(oscillator)) return;
  const [head, phase] = oscillator,
    ring = new SparseRing(["x", ...parameters], "lex"),
    P = expand(ring, phase),
    U = expand(ring, base),
    E = expand(ring, m);
  if (
    !P ||
    !U ||
    !E ||
    E.terms.some(([e]) => e[0]) ||
    P.terms.some(([e]) => e[0] > 2) ||
    U.terms.some(([e]) => e[0] > 1)
  )
    return;
  const coefficients = [
    coefficientX(P, 0),
    coefficientX(P, 1),
    coefficientX(P, 2),
    coefficientX(U, 0),
    coefficientX(U, 1),
  ].map((p) => polynomialFormula(p));
  if (coefficients.some((v) => v === undefined)) return;
  const [a, b, c, offset, slope] = coefficients as Formula[];
  if (slope === 0) return;
  const sign = head === "Sin" || head === "Cos" ? -1 : 1,
    companion = { Sin: "Cos", Cos: "Sin", Sinh: "Cosh", Cosh: "Sinh" }[head]!;
  let j = "j",
    l = "l";
  while (parameters.includes(j)) j += "j";
  while (parameters.includes(l)) l += "l";
  const nonnegativePower = (v: Formula, k: Formula) => choose(k, 1, pow(v, k));
  function primitive(
    y: Formula,
    A: Formula,
    B: Formula,
    exponent: Formula,
    regular?: { weight: Formula; ratio: Formula },
  ) {
    if (B === 0 && c === 0 && !regular) {
      const degree = add(1, exponent);
      return choose(
        y,
        0,
        mul(
          mul(y, amplitude),
          mul(
            [head, A],
            choose(degree, div(["Ln", pow(y, 2)], 2), div(1, degree)),
          ),
        ),
      );
    }
    const L = mul(B, y),
      Q = mul(c, pow(y, 2));
    function section(parity: number): Formula {
      const k = binary("Add", binary("Multiply", 2, j), parity),
        d = binary("Add", binary("Add", 1, exponent), binary("Add", k, l));
      const monomial = mul(
        nonnegativePower(L, sub(k, l)),
        nonnegativePower(Q, l),
      );
      const scaled = mul(binary("Binomial", k, l), monomial);
      const degree = binary("Add", 1, binary("Add", k, l));
      const moment: Formula = regular
        ? div(
            [
              "Hypergeometric2F1",
              2,
              degree,
              add(1, degree),
              ["Negate", regular.ratio],
            ],
            degree,
          )
        : choose(d, div(["Ln", pow(y, 2)], 2), div(1, d));
      const inner: Formula = ["Sum", mul(scaled, moment), ["Limits", l, 0, k]];
      return [
        "Sum",
        mul(div(pow(sign, j), ["Factorial", k]), inner),
        ["Limits", j, 0, "PositiveInfinity"],
      ];
    }
    const derivative: Formula = [companion, A];
    const out = mul(
      mul(y, regular ? regular.weight : amplitude),
      add(
        mul([head, A], section(0)),
        mul(head === "Cos" ? ["Negate", derivative] : derivative, section(1)),
      ),
    );
    return regular ? out : choose(y, 0, out);
  }
  const shift = div(offset, slope),
    y = add("x", shift),
    A = add(sub(a, mul(b, shift)), mul(c, pow(shift, 2))),
    B = sub(b, mul(mul(2, c), shift));
  const moving = primitive(y, A, B, m),
    value =
      typeof slope === "number"
        ? moving
        : choose(slope, primitive("x", a, b, 0), moving);
  let stable: Formula | undefined;
  let anchor: Formula | undefined;
  if (
    regularCenter &&
    c !== 0 &&
    offset !== 0 &&
    (typeof m !== "number" || m === -2)
  ) {
    // On the component containing 0 use 0. Reflect 0 in the pole to
    // obtain a regular anchor on the other component.
    anchor = [
      "Which",
      ["GreaterEqual", ["Re", div(base, offset)], 0],
      0,
      "True",
      mul(-2, shift),
    ];
    const h = sub("x", anchor),
      v = add(offset, mul(slope, anchor));
    const atAnchor = add(a, add(mul(b, anchor), mul(c, pow(anchor, 2))));
    const linear = add(b, mul(mul(2, c), anchor));
    const local = primitive(h, atAnchor, linear, -2, {
      weight: pow(v, -2),
      ratio: div(mul(slope, h), v),
    });
    const regular =
      typeof offset === "number" ? local : choose(offset, moving, local);
    const square = m === -2 ? regular : choose(add(2, m), regular, moving);
    stable =
      typeof slope === "number"
        ? square
        : choose(slope, primitive("x", a, b, 0), square);
  }
  const stableText = stable === undefined ? undefined : JSON.stringify(stable);
  function assess(candidate: Formula): Verdict {
    const regular =
      stableText !== undefined && JSON.stringify(candidate) === stableText;
    if (!regular && !same(value, candidate))
      return {
        status: "unchecked",
        reason:
          "The submitted Taylor coefficients, resonance or affine-center branch differ.",
        open: ["quadratic_wave_moments"],
      };
    // Verify the change of origin without division, including the linear coefficient.
    const C = coefficientX(P!, 2),
      D = coefficientX(U!, 0),
      S = coefficientX(U!, 1),
      linear = coefficientX(P!, 1),
      center = coefficientX(P!, 0)
        .mul(S.pow(2))
        .sub(linear.mul(D).mul(S))
        .add(C.mul(D.pow(2))),
      first = linear.mul(S).sub(C.mul(D).scale([2n, 1n])),
      sy = U!;
    const restored = center.add(first.mul(sy)).add(C.mul(sy.pow(2)));
    if (!restored.equals(P!.mul(S.pow(2))))
      return {
        status: "unchecked",
        reason: "The polynomial change of center is unresolved.",
        open: ["quadratic_phase_translation"],
      };
    if (regular)
      return {
        status: "proven",
        reason:
          "For a moving inverse-square weight with nonzero offset, the anchor and x lie on the same side of the pole. Along their segment the affine weight is v(1+λt) with λ>−1. Expanding the quadratic wave gives a factorial majorant on that segment. The Euler integral of t^(k+l)/(1+λt)^2 gives the submitted Gauss moment. Differentiating at the moving endpoint recovers the integrand. The other parameter strata retain the homogeneous Taylor and resonance branches.",
        artifact: {
          phase,
          weight: amplitude,
          componentAnchor: anchor,
          clearedPhase: restored.toJSON(),
          degree: ["Add", 1, ["Add", "k", "l"]],
          moment: "2F1(2,D;D+1;−λ)/D",
          guards:
            "slope and offset nonzero, exponent = −2, anchor on the same component",
        },
      };
    return {
      status: "proven",
      reason:
        "In the translated coordinate the unchanged weight is homogeneous under positive dilation. Each binomial Taylor term of order k and quadratic index l has primitive multiplier 1/(1+m+k+l), or ln|y| at resonance. The factorial majorant gives local uniform convergence of the series and its derivative. At an admitted origin the difference quotient has the integrand limit. A stationary weight is constant.",
      artifact: {
        phase,
        weight: amplitude,
        originShift: shift,
        clearedPhase: restored.toJSON(),
        degree: ["Add", ["Add", 1, m], ["Add", "k", "l"]],
        secondDerivativeMultiplier: sign,
        convergence:
          "The order-k absolute coefficient sum is bounded by (|B y|+|C y²|)^k/k!. The reciprocal degrees are bounded beyond the finite resonances.",
      },
    };
  }
  return {
    method: stableText
      ? "integrate quadratic Taylor moments with a regular inverse-square anchor"
      : "integrate Taylor moments around the affine weight's zero",
    premises: [],
    value: (): Formula => (stableText ? JSON.parse(stableText) : value),
    assess,
  };
}
