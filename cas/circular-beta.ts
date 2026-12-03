import { elementaryTangentPower } from "./elementary-tangent-power.ts";
import { pushCoordinate } from "./trig-substitution.ts";
// Rational powers of the sine and cosine of one real affine angle.
import {
  type Formula,
  numberValue,
  rationalDenominator,
  proposeLogs,
  checkLogs,
} from "./logarithmic.ts";
import {
  rational,
  plus,
  times,
  one,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Divide", a, b];
const pow = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Power", a, b];
const neg = (a: Formula): Formula =>
  typeof a === "number" ? -a : ["Negate", a];
const sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
const sign = (v: Formula): Formula =>
  typeof v === "number"
    ? v < 0
      ? -1
      : 1
    : ["Which", ["Greater", v, 0], 1, "True", -1];
const half: Rational = [1n, 2n];
type Axis = 0 | 1;
type Factor = {
  axis: Axis;
  scale: Formula;
  degree: number;
  order: Rational;
  inverted: boolean;
  ratio: boolean;
};
const sameRational = (a: Rational, b: Rational) =>
  a[0] === b[0] && a[1] === b[1];
function literal(f: Formula): Rational | undefined {
  if (typeof f === "number" && Number.isSafeInteger(f))
    return rational(BigInt(f));
  if (typeof f !== "object") return;
  if (f[0] === "Negate" && f.length === 2) {
    const a = literal(f[1]);
    return a && times(a, [-1n, 1n]);
  }
  if (
    f[0] === "Divide" &&
    f.length === 3 &&
    typeof f[1] === "number" &&
    typeof f[2] === "number" &&
    Number.isSafeInteger(f[1]) &&
    Number.isSafeInteger(f[2]) &&
    f[2] !== 0
  )
    return rational(BigInt(f[1]), BigInt(f[2]));
}
// The beta differential in u=sin²(theta) has exponents A−1 and B−1.
// Return B_u(A,B)/(2 u^A), including a terminating binomial if B is integral.
function betaMoment(A: Rational, B: Rational, u: Formula): Formula {
  if (B[1] === 1n && B[0] > 0n && B[0] <= 32n) {
    let out: Formula = 0,
      c = 1n;
    for (let j = 0n; j < B[0]; j++) {
      const index = plus(A, [j, 1n]);
      const multiplier = numberValue(rational(c * index[1], 2n * index[0]));
      out = add(
        out,
        j === 0n ? multiplier : mul(multiplier, pow(u, Number(j))),
      );
      c = (-c * (B[0] - 1n - j)) / (j + 1n);
    }
    return out;
  }
  return div(
    [
      "Hypergeometric2F1",
      numberValue(plus(one, times(B, [-1n, 1n]))),
      numberValue(A),
      numberValue(plus(A, one)),
      u,
    ],
    numberValue(times([2n, 1n], A)),
  );
}
// Verify a coordinate primitive H before substituting the actual angle.
// A terminating moment satisfies 2(uH' + AH) = (1-u)^(B-1) exactly.
function checkedMoment(A: Rational, B: Rational) {
  const H = betaMoment(A, B, "x");
  const ring = new SparseRing(["x"], "lex"),
    u = ring.generator("x");
  const polynomial = expand(ring, H);
  if (polynomial) {
    if (B[1] !== 1n || B[0] < 1n || B[0] > 32n) return;
    const derivative = u
      .mul(differentiateX(polynomial))
      .add(polynomial.scale(A))
      .scale([2n, 1n]);
    if (
      !derivative.equals(
        ring
          .constant(1)
          .sub(u)
          .pow(Number(B[0] - 1n)),
      )
    )
      return;
  } else {
    const scale = times([2n, 1n], A);
    const divided = typeof H === "object" && H[0] === "Divide";
    const hyper = divided ? H[1] : H,
      denominator = literal(divided ? H[2] : 1);
    if (
      !denominator ||
      !sameRational(denominator, scale) ||
      typeof hyper !== "object" ||
      hyper.length !== 5 ||
      hyper[0] !== "Hypergeometric2F1" ||
      hyper[4] !== "x"
    )
      return;
    const alpha = literal(hyper[1]),
      beta = literal(hyper[2]),
      gamma = literal(hyper[3]);
    if (
      !alpha ||
      !beta ||
      !gamma ||
      !sameRational(plus(alpha, B), one) ||
      !sameRational(beta, A) ||
      !sameRational(gamma, plus(A, one))
    )
      return;
  }
  return (z: Formula) => pushCoordinate(H, z);
}
export function circularBeta(input: Formula, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex");
  const factors: Factor[] = [],
    guards: Formula[] = [];
  let hyperbolic: boolean | undefined;
  let angle: Formula | undefined,
    scalar: Formula = 1;
  function collect(v: Formula, inverted: boolean): boolean {
    if (
      typeof v === "object" &&
      v.length === 3 &&
      (v[0] === "Multiply" || v[0] === "Divide")
    )
      return (
        collect(v[1], inverted) &&
        collect(v[2], v[0] === "Divide" ? !inverted : inverted)
      );
    const constant = expand(ring, v);
    if (constant && constant.terms.every(([e]) => e[0] === 0)) {
      scalar = inverted ? div(scalar, v) : mul(scalar, v);
      if (inverted) guards.push(["NotEqual", v, 0]);
      return true;
    }
    let base = v,
      order: Rational = one;
    if (typeof v === "object" && v.length === 2 && v[0] === "Sqrt") {
      base = v[1];
      order = half;
    } else if (typeof v === "object" && v.length === 3 && v[0] === "Power") {
      const q = literal(v[2]);
      if (!q || q[0] === 0n || q[0] > 64n || q[0] < -64n || q[1] > 32n)
        return false;
      base = v[1];
      order = q;
    }
    let scale: Formula = 1,
      axisTerm = base;
    if (
      typeof base === "object" &&
      base[0] === "Multiply" &&
      base.length === 3
    ) {
      for (const [a, b] of [
        [base[1], base[2]],
        [base[2], base[1]],
      ]) {
        if (expand(ring, a)?.terms.every(([e]) => e[0] === 0)) {
          scale = a;
          axisTerm = b;
          break;
        }
      }
    }
    let degree = 1;
    if (
      typeof axisTerm === "object" &&
      axisTerm[0] === "Power" &&
      axisTerm.length === 3 &&
      typeof axisTerm[2] === "number" &&
      Number.isInteger(axisTerm[2]) &&
      axisTerm[2] > 0 &&
      axisTerm[2] <= 32
    ) {
      degree = axisTerm[2];
      axisTerm = axisTerm[1];
    }
    if (
      typeof axisTerm !== "object" ||
      axisTerm.length !== 2 ||
      ![
        "Sin",
        "Cos",
        "Sec",
        "Csc",
        "Tan",
        "Cot",
        "Sinh",
        "Cosh",
        "Sech",
        "Csch",
        "Tanh",
        "Coth",
      ].includes(axisTerm[0])
    )
      return false;
    if (
      angle !== undefined &&
      JSON.stringify(angle) !== JSON.stringify(axisTerm[1])
    )
      return false;
    angle = axisTerm[1];
    const hyper = axisTerm[0].endsWith("h");
    if (hyperbolic !== undefined && hyperbolic !== hyper) return false;
    hyperbolic = hyper;
    const head = hyper ? axisTerm[0].slice(0, -1) : axisTerm[0];
    const axis: Axis = ["Sin", "Csc", "Tan"].includes(head) ? 0 : 1;
    if (["Sec", "Csc"].includes(head)) {
      if (!hyper || axis === 0)
        guards.push([
          "NotEqual",
          [(axis === 0 ? "Sin" : "Cos") + (hyper ? "h" : ""), angle],
          0,
        ]);
      degree = -degree;
    }
    const ratio = head === "Tan" || head === "Cot";
    if (ratio && (!hyper || axis === 1))
      guards.push([
        "NotEqual",
        [(axis === 0 ? "Cos" : "Sin") + (hyper ? "h" : ""), angle],
        0,
      ]);
    const nonzero = inverted || order[0] < 0n;
    if (order[1] % 2n === 0n)
      guards.push([nonzero ? "Greater" : "GreaterEqual", base, 0]);
    else if (nonzero) guards.push(["NotEqual", base, 0]);
    factors.push({ axis, scale, degree, order, inverted, ratio });
    return true;
  }
  if (
    !collect(input, false) ||
    angle === undefined ||
    !factors.some((f) => f.order[1] !== 1n)
  )
    return;
  const phaseRing = parameters.includes("Pi")
    ? ring
    : new SparseRing(["x", ...parameters, "Pi"], "lex");
  const phase = expand(phaseRing, angle);
  if (!phase || phase.terms.some(([e]) => e[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(phase, 1));
  if (slope === undefined) return;
  const waves: Formula[] = [
    ["Sin", angle],
    ["Cos", angle],
  ];
  const degrees: Rational[] = [zero, zero];
  const excluded = [false, false],
    fixed: Array<Formula | undefined> = [undefined, undefined];
  for (const f of factors) {
    const weight = times(f.order, [
      BigInt(f.degree) * (f.inverted ? -1n : 1n),
      1n,
    ]);
    degrees[f.axis] = plus(degrees[f.axis], weight);
    if (f.ratio) {
      degrees[1 - f.axis] = plus(degrees[1 - f.axis], times(weight, [-1n, 1n]));
      excluded[1 - f.axis] = true;
    }
    excluded[f.axis] ||= f.degree < 0 || f.inverted || f.order[0] < 0n;
    if (!f.ratio && f.order[1] % 2n === 0n && f.degree % 2 !== 0) {
      const proposed = sign(f.scale);
      if (
        fixed[f.axis] !== undefined &&
        JSON.stringify(fixed[f.axis]) !== JSON.stringify(proposed)
      )
        return;
      fixed[f.axis] = proposed;
    }
  }
  function at(s: Formula, c: Formula) {
    let value = scalar;
    for (const f of factors) {
      const coordinate = f.axis === 0 ? s : c;
      const wave = f.ratio ? div(coordinate, f.axis === 0 ? c : s) : coordinate;
      const base = mul(f.scale, pow(wave, f.degree));
      const w = pow(base, numberValue(f.order));
      value = f.inverted ? div(value, w) : mul(value, w);
    }
    return value;
  }
  const indices = degrees.map((d) => times(plus(one, d), half));
  if (hyperbolic) indices[1] = times(plus(degrees[0], degrees[1]), [-1n, 2n]);
  const integer = (a: Rational) => a[1] === 1n;
  const elementary =
    integer(indices[0]) ||
    integer(indices[1]) ||
    integer(plus(indices[0], indices[1]));
  let primitive: Formula | undefined, chart: string | undefined;
  const coordinates: Axis[] =
    fixed.every((v) => v !== undefined) && sameRational(indices[0], indices[1])
      ? [1, 0]
      : [0, 1];
  if (hyperbolic) {
    const [A, B] = indices;
    if (A[0] <= 0n && integer(A)) return;
    const H = checkedMoment(A, B);
    if (!H) return;
    const y: Formula = ["Tanh", angle];
    primitive = mul(at(y, 1), mul(y, H(pow(y, 2))));
    chart = "hyperbolic tangent coordinate";
    // A pole splits the two half-lines. There exp(-2|theta|) stays
    // small in the tails and introduces no singularity inside a component.
    if (excluded[0] && factors.every((f) => f.axis === 0 && !f.ratio)) {
      const k = degrees[0],
        endIndex = times(k, [-1n, 2n]),
        poleIndex = plus(one, k);
      if (endIndex[0] > 0n || !integer(endIndex)) {
        const moment = checkedMoment(endIndex, poleIndex);
        if (!moment) return;
        const sinh: Formula = ["Sinh", angle],
          side = div(sinh, ["Sqrt", pow(sinh, 2)]);
        const z: Formula = ["Exp", mul(-2, mul(side, angle))];
        primitive = mul(
          neg(side),
          mul(
            at(side, 1),
            mul(
              pow(2, numberValue(times(k, [-1n, 1n]))),
              mul(pow(z, numberValue(endIndex)), moment(z)),
            ),
          ),
        );
        indices[0] = endIndex;
        indices[1] = poleIndex;
        chart = "decaying exponential on a hyperbolic half-line";
      }
    }
  }
  for (const axis of hyperbolic ? [] : coordinates) {
    const other = 1 - axis,
      A = indices[axis],
      B = indices[other],
      y = waves[axis],
      w = waves[other];
    // An actual source pole or a one-sided radical makes the transverse
    // sign constant on each admitted interval, including finite endpoints.
    if (
      (A[0] <= 0n && integer(A)) ||
      (fixed[other] === undefined && !excluded[other])
    )
      continue;
    const H = checkedMoment(A, B);
    if (!H) return;
    const transverse = fixed[other] ?? div(w, ["Sqrt", pow(w, 2)]);
    const amplitude = axis === 0 ? at(y, transverse) : at(transverse, y);
    // Euler's beta differential reduces to dy/(1-y²) in the
    // reciprocal first-power case. atanh has no removable hole at y=0.
    const coordinateMoment =
      sameRational(A, half) && sameRational(B, zero)
        ? (["Arctanh", y] as Formula)
        : mul(y, H(pow(y, 2)));
    primitive = mul(
      axis === 0 ? transverse : neg(transverse),
      mul(amplitude, coordinateMoment),
    );
    chart = axis === 0 ? "sine coordinate" : "cosine coordinate";
    break;
  }
  if (
    primitive === undefined &&
    indices.every((A) => integer(A) && A[0] <= 0n) &&
    excluded.every(Boolean)
  ) {
    const [A, B] = indices;
    const den = mul(
      pow("x", Number(1n - A[0])),
      pow(sub(1, "x"), Number(1n - B[0])),
    );
    const rationalSource = rationalDenominator(div(1, den));
    if (!rationalSource) return;
    const R = proposeLogs(rationalSource, true);
    if (R === undefined || checkLogs(rationalSource, R).status !== "proven")
      return;
    const [s, c] = waves,
      ss = div(s, ["Sqrt", pow(s, 2)]),
      sc = div(c, ["Sqrt", pow(c, 2)]);
    primitive = div(
      mul(mul(ss, sc), mul(at(ss, sc), pushCoordinate(R, pow(s, 2)))),
      2,
    );
    chart = "rational beta differential between source poles";
  }
  if (primitive === undefined) {
    const [A, B] = indices;
    if (A[0] <= 0n || B[0] <= 0n || fixed.some((v) => v !== undefined)) return;
    // Decompose the real amplitude into four sign characters. The sole
    // nonperiodic character has mean 2*J/pi, J = B(A,B)/2.
    const parity = [0, 0];
    for (const f of factors) {
      if (f.order[1] % 2n && f.order[0] % 2n && f.degree % 2)
        parity[f.axis] ^= 1;
    }
    const [s, c] = waves,
      S: Formula = ["Sqrt", pow(s, 2)],
      C: Formula = ["Sqrt", pow(c, 2)],
      u = pow(s, 2);
    const H = checkedMoment(A, B),
      K = checkedMoment(B, A);
    if (!H || !K) return;
    const J = mul(pow(S, numberValue(times([2n, 1n], A))), H(u));
    const Jc = mul(pow(C, numberValue(times([2n, 1n], B))), K(pow(c, 2)));
    // Use the locally analytic continuation of each real sign. At a
    // quadrant boundary the correction multiplying that sign is zero.
    const localSign = (v: Formula, absolute: Formula): Formula => [
      "Which",
      ["Equal", v, 0],
      0,
      "True",
      div(v, absolute),
    ];
    const ss = localSign(s, S),
      sc = localSign(c, C);
    if (parity[0] && parity[1]) primitive = J;
    else if (parity[0]) primitive = neg(mul(sc, Jc));
    else if (parity[1]) primitive = mul(ss, J);
    else {
      const mean = div(mul(2, H(1)), "Pi");
      primitive = add(
        mul(mean, angle),
        mul(mul(ss, sc), sub(J, mul(mean, ["Arcsin", S]))),
      );
    }
    primitive = mul(at(1, 1), primitive);
    chart = "matched quarters";
  }
  let rationalMoment:
    | {
        numeratorDegree: number;
        properNumeratorDegree: number;
        denominatorDegree: number;
      }
    | undefined;
  if (
    !hyperbolic &&
    plus(degrees[0], degrees[1])[0] === 0n &&
    excluded.some(Boolean)
  ) {
    const axis = excluded[1] ? 0 : 1,
      d = degrees[axis],
      other = waves[1 - axis];
    const t: Formula = [axis === 0 ? "Tan" : "Cot", angle],
      magnitude: Formula = ["Sqrt", pow(t, 2)];
    const u = pow(magnitude, numberValue([1n, d[1]]));
    const moment = elementaryTangentPower(u, d);
    if (moment) {
      const st = div(t, magnitude),
        sw = div(other, ["Sqrt", pow(other, 2)]);
      const signedAxis = mul(st, sw);
      const coefficient = axis === 0 ? at(signedAxis, sw) : at(sw, signedAxis);
      primitive = [
        "Which",
        ["Equal", t, 0],
        0,
        "True",
        mul(axis === 0 ? st : neg(st), mul(coefficient, moment.value)),
      ];
      chart = "rationalized tangent power with conjugate partial fractions";
      rationalMoment = {
        numeratorDegree: moment.sourceDegree,
        properNumeratorDegree: moment.reducedDegree,
        denominatorDegree: moment.denominatorDegree,
      };
    }
  }
  // A vanishing scale gives zero wherever the corresponding factor and
  // its source product are defined. A negative scale under an even root
  // of an even power can admit only zeros of that wave.
  for (const f of factors) {
    if (f.scale !== 1)
      primitive = ["Which", ["Equal", f.scale, 0], 0, "True", primitive];
    if (f.order[1] % 2n === 0n && f.degree % 2 === 0 && f.scale !== 1)
      primitive = ["Which", ["Greater", 0, f.scale], 0, "True", primitive];
  }
  const moving = div(primitive, slope);
  const F: Formula =
    typeof slope === "number"
      ? slope === 0
        ? mul("x", input)
        : moving
      : ["Which", ["Equal", slope, 0], mul("x", input), "True", moving];
  const expected = JSON.stringify(F);
  const premises = [
    ...new Map(guards.map((v) => [JSON.stringify(v), v])).values(),
  ].map((g, i) => ({
    id: "wave-domain-" + (i + 1),
    expression: mathExpression(g),
  }));
  return {
    method: hyperbolic
      ? "incomplete beta substitution for rational hyperbolic powers"
      : "incomplete beta substitution for rational sine and cosine powers",
    premises,
    value: (): Formula => JSON.parse(expected),
    assess(v: Formula): Verdict {
      if (JSON.stringify(v) !== expected)
        return {
          status: "unchecked",
          reason:
            "The submitted beta parameters, branch or period correction differs.",
          open: ["circular_beta_derivative"],
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason: rationalMoment
          ? "Taking the positive denominator root of the slope magnitude gives a rational differential. Division reduces its numerator degree. The simple poles of u^(2q)+1 have residues given by the derivative of the denominator. Pairing complex conjugates gives the submitted real logarithms and arctangents, matched at an admitted zero. The source pole fixes the transverse sign on the component."
          : chart === "decaying exponential on a hyperbolic half-line"
            ? "The original sinh pole excludes the origin of the phase. On each half-line put z=exp(-2|theta|). Then |sinh(theta)|=(1-z)/(2 sqrt(z)), and dtheta=-sign(theta) dz/(2z). Positive dilation preserves the original real powers, and the checked beta differential gives their primitive. A stationary phase gives the original constant times x."
            : hyperbolic
              ? "With y=tanh(theta), cosh(theta) is positive, sinh(theta)=y cosh(theta) and dtheta=dy/(1-y²). The original signed powers retain their bases under positive dilation. The checked beta differential gives the derivative throughout each admitted component, with a continuous limit at an admitted origin. A stationary angle gives the constant integrand times x."
              : "Positive dilation on each quadrant gives the two rational degrees. Substitution of the squared sine or cosine yields the incomplete beta differential. Where a transverse zero is admitted the finite beta endpoint and continuity give its one-sided derivative. Matched quarters use the complete beta integral as their common increment. A stationary angle gives the constant integrand times x.",
        artifact: {
          angle,
          slope,
          chart,
          ...(rationalMoment && { partialFractions: rationalMoment }),
          degrees: degrees.map(numberValue),
          indices: indices.map(numberValue),
          chebyshev: {
            elementary,
            criterion:
              "A, B, or A+B is an integer for the nonzero binomial differential",
          },
          normalization: "https://dlmf.nist.gov/8.17.E7",
        },
      };
    },
  };
}
