// Real moments on [0,L] or [0,infinity), with exact rational scales.
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { literal, type Formula } from "./logarithmic.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  one,
  zero,
  rational,
  plus,
  times,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const is = (
  v: Formula,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const neg = ([p, q]: Rational): Rational => [-p, q];
const inv = ([p, q]: Rational) => rational(q, p);
const same = (a: Rational, b: Rational) => a[0] === b[0] && a[1] === b[1];
function expr(q: Rational): Formula {
  const f = literal(q);
  if (f === undefined)
    throw RangeError("Magnitude exceeds exact literal budget");
  return f;
}
function affine(f: Formula, ring: SparseRing) {
  const p = expand(ring, f);
  if (!p || p.terms.some(([[n]]) => n > 1)) return;
  const ab = [zero, zero];
  for (const [[n], c] of p.terms) ab[n] = c;
  return ab;
}
function slope(f: Formula, ring: SparseRing) {
  const a = affine(f, ring);
  return a && !a[0][0] ? a[1] : undefined;
}
function root(a: Rational): Formula {
  const q = rationalSquareRoot(a);
  return q ? expr(q) : ["Sqrt", expr(a)];
}
function match(command: Formula) {
  if (!is(command, "Integrate", 2) || !is(command[2], "Tuple", 3)) return;
  const [, x, lo, hi] = command[2],
    f = command[1];
  if (
    typeof x !== "string" ||
    ["Pi", "EulerGamma", "PositiveInfinity"].includes(x) ||
    lo !== 0
  )
    return;
  const ring = new SparseRing([x], "lex");
  const factors = is(f, "Multiply", 2) ? f.slice(1) : [f];
  let value: Formula,
    theorem: string,
    endpoints: string[],
    argument: string,
    scales: Rational[],
    convergence = "absolute";
  const pi2: Formula = ["Divide", ["Power", "Pi", 2], 6];
  if (hi !== "PositiveInfinity") {
    const L = affine(hi, ring);
    if (
      !L ||
      L[1][0] ||
      L[0][0] <= 0n ||
      factors.length !== 2 ||
      !factors.every((v) => is(v, "Ln", 1))
    )
      return;
    const k = inv(L[0]);
    const args = factors.map((v) => affine((v as readonly Formula[])[1], ring));
    if (
      !args.some((a) => a && !a[0][0] && same(a[1], k)) ||
      !args.some((a) => a && same(a[0], one) && same(a[1], neg(k)))
    )
      return;
    const moment: Formula = ["Subtract", 2, pi2];
    value = same(L[0], one) ? moment : ["Multiply", expr(L[0]), moment];
    theorem = "mixed logarithmic beta moment";
    scales = [L[0]];
    endpoints = [
      "After rescaling, the product is O(u |log u|) at zero.",
      "Reflection gives the same integrable bound at one.",
    ];
    argument =
      "Set u=x/L. Differentiating the beta integral once in each parameter at (1,1) gives 1−trigamma(2)=2−pi²/6. A common integrable power-log bound around (1,1) permits both derivatives.";
  } else {
    const bessel = factors.find((v) => is(v, "BesselJ", 2));
    const exponential = factors.find((v) => is(v, "Exp", 1));
    const sq = factors.find((v) => is(v, "Power", 2) && v[2] === 2);
    if (bessel && is(bessel, "BesselJ", 2) && bessel[1] === 0) {
      if (factors.length !== 1 + (exponential ? 1 : 0)) return;
      const b = slope(bessel[2], ring),
        c =
          exponential && is(exponential, "Exp", 1)
            ? slope(exponential[1], ring)
            : zero;
      if (!b || !c || c[0] > 0n || (!c[0] && !b[0])) return;
      const a = neg(c),
        sum = plus(times(a, a), times(b, b));
      const denom = root(sum);
      value = denom === 1 ? 1 : ["Divide", 1, denom];
      scales = [a, b];
      theorem = "Laplace integral of J0";
      convergence = a[0] ? "absolute" : "conditional";
      endpoints = [
        "J0 is continuous at the finite endpoint.",
        a[0]
          ? "Bound |J0| by one and integrate the exponential envelope."
          : "The first cosine term of the large-argument expansion converges by Dirichlet; its remainder is O(x^(-3/2)).",
      ];
      argument =
        "For positive damping use the angular cosine integral for J0 and interchange absolutely. Integrating in x and then substituting the tangent in the angular integral gives 1/sqrt(a²+b²). At zero damping use the Abel limit of the separately convergent improper integral.";
    } else if (
      exponential &&
      is(exponential, "Exp", 1) &&
      sq &&
      is(sq, "Power", 2) &&
      is(sq[1], "Ln", 1) &&
      factors.length === 2
    ) {
      const c = slope(exponential[1], ring),
        b = slope(sq[1][1], ring);
      if (!c || c[0] >= 0n || !b || b[0] <= 0n) return;
      const a = neg(c),
        k = times(b, inv(a));
      const shifted: Formula = same(k, one)
        ? "EulerGamma"
        : ["Subtract", ["Ln", expr(k)], "EulerGamma"];
      const integral: Formula = ["Add", ["Power", shifted, 2], pi2];
      value = same(a, one) ? integral : ["Divide", integral, expr(a)];
      theorem = "second logarithmic gamma moment";
      scales = [a, b];
      endpoints = [
        "Squared logarithms are integrable at zero.",
        "Positive exponential decay dominates every power of log x at infinity.",
      ];
      argument =
        "Scale by a and differentiate the gamma integral twice at shape one, using gamma(1)=1, digamma(1)=−EulerGamma and trigamma(1)=pi²/6. On a neighborhood of one, power-log envelopes dominate at both endpoints.";
    } else if (
      sq &&
      is(sq, "Power", 2) &&
      is(sq[1], "Erfc", 1) &&
      factors.length === 1
    ) {
      const a = slope(sq[1][1], ring);
      if (!a || a[0] <= 0n) return;
      const top: Formula = ["Subtract", 2, ["Sqrt", 2]],
        den: Formula = ["Sqrt", "Pi"];
      value = ["Divide", top, same(a, one) ? den : ["Multiply", expr(a), den]];
      theorem = "squared complementary error function moment";
      scales = [a];
      endpoints = [
        "erfc(0)=1 is finite.",
        "The Gaussian tail estimate ensures absolute convergence and a zero boundary term in integration by parts.",
      ];
      argument =
        "Scale to unit slope and integrate by parts twice, using erfc′(u)=−2 exp(−u²)/sqrt(pi). The remaining Gaussian integral on the positive half-line yields (2−sqrt(2))/sqrt(pi).";
    } else return;
  }
  function assess(candidate: Formula): Verdict {
    // Re-derive this closed form from the request and require its exact syntax.
    if (JSON.stringify(candidate) !== JSON.stringify(value))
      return {
        status: "unchecked",
        reason:
          "The submitted value has not been related to the exact moment formula.",
        open: ["closed_form_identity"],
      };
    return {
      status: "proven",
      reason: argument,
      artifact: {
        theorem,
        scales: scales.map(format),
        convergence,
        lowerEndpoint: endpoints[0],
        upperEndpoint: endpoints[1],
      },
    };
  }
  return { value, assess };
}
export function specialMoment(command: Formula) {
  try {
    return match(command);
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
  }
}
