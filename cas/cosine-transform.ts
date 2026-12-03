// Unnormalized cosine transforms on the real line and its positive half.
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  type Rational,
  plus,
  times,
  rational,
  zero,
  one,
  format,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const is = (
  v: Formula,
  h: string,
  arity: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === arity + 1;
const negate = ([p, q]: Rational): Rational => [-p, q];
const ratio = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const same = (a: Rational, b: Rational) => a[0] === b[0] && a[1] === b[1];
function coefficients(f: Formula, ring: SparseRing, degree: number) {
  const polynomial = expand(ring, f);
  if (!polynomial || polynomial.terms.some(([[e]]) => e > degree)) return;
  const data = Array<Rational>(degree + 1).fill(zero);
  for (const [[e], c] of polynomial.terms) data[e] = c;
  return data;
}
const constants = new SparseRing(["unused"], "lex");
function number(f: Formula) {
  if (
    typeof f === "string" ||
    (Array.isArray(f) && f.flat(Infinity).includes("unused"))
  )
    return;
  if (is(f, "Rational", 2)) f = ["Divide", f[1], f[2]];
  return coefficients(f, constants, 0)?.[0];
}
// Every accepted factor is positive. Squaring its rational scale permits
// exact extraction and comparison of Gaussian normalization constants.
type Magnitude = {
  scaleSquared: Rational;
  pi: Rational;
  exponential: Rational;
};
function magnitude(v: Formula): Magnitude | undefined {
  const c = number(v);
  if (c && c[0] > 0n)
    return { scaleSquared: times(c, c), pi: zero, exponential: zero };
  if (v === "Pi") return { scaleSquared: one, pi: one, exponential: zero };
  if (v === "ExponentialE")
    return { scaleSquared: one, pi: zero, exponential: one };
  if (is(v, "Exp", 1) || (is(v, "Power", 2) && v[1] === "ExponentialE")) {
    const b = number(v[v.length - 1]);
    if (b) return { scaleSquared: one, pi: zero, exponential: b };
    return;
  }
  if (is(v, "Sqrt", 1)) {
    const m = magnitude(v[1]);
    const q = m && rationalSquareRoot(m.scaleSquared);
    if (m && q)
      return {
        scaleSquared: q,
        pi: times(m.pi, [1n, 2n]),
        exponential: times(m.exponential, [1n, 2n]),
      };
    return;
  }
  if (!is(v, "Divide", 2) && !is(v, "Multiply", 2)) return;
  const a = magnitude(v[1]),
    b = magnitude(v[2]);
  if (!a || !b) return;
  const d = v[0] === "Divide";
  return {
    scaleSquared: d
      ? ratio(a.scaleSquared, b.scaleSquared)
      : times(a.scaleSquared, b.scaleSquared),
    pi: plus(a.pi, d ? negate(b.pi) : b.pi),
    exponential: plus(a.exponential, d ? negate(b.exponential) : b.exponential),
  };
}
export function cosineTransform(command: Formula) {
  if (!is(command, "Integrate", 2) || !is(command[2], "Tuple", 3)) return;
  const [, x, lo, hi] = command[2],
    f = command[1];
  if (
    typeof x !== "string" ||
    ["Pi", "ExponentialE", "unused"].includes(x) ||
    hi !== "PositiveInfinity" ||
    (lo !== 0 && lo !== "NegativeInfinity")
  )
    return;
  const ring = new SparseRing([x], "lex"),
    half = lo === 0;
  let decay: Rational,
    scale: Formula,
    theorem: string,
    details: string,
    bound: string;
  let amplitudeSquared: Rational, piPower: Rational;
  const weight = half ? rational(1n, 2n) : one;
  const gaussian = is(f, "Multiply", 2),
    lorentzian = is(f, "Divide", 2);
  if (!gaussian && !lorentzian) return;
  const wave = gaussian && is(f[2], "Cos", 1) ? f[2] : f[1];
  if (!is(wave, "Cos", 1)) return;
  const slope = coefficients(wave[1], ring, 1);
  if (!slope || slope[0][0]) return;
  const b = slope[1];
  if (gaussian) {
    const envelope = wave === f[1] ? f[2] : f[1];
    if (!is(envelope, "Exp", 1)) return;
    const poly = coefficients(envelope[1], ring, 2);
    if (!poly || poly[0][0] || poly[1][0] || poly[2][0] >= 0n) return;
    const a = negate(poly[2]),
      rate = literal(a);
    if (rate === undefined) return;
    decay = ratio(negate(times(b, b)), times([4n, 1n], a));
    scale = ["Sqrt", same(a, one) ? "Pi" : ["Divide", "Pi", rate]];
    if (half) scale = ["Divide", scale, 2];
    amplitudeSquared = ratio(times(weight, weight), a);
    piPower = [1n, 2n];
    theorem = "Gaussian cosine transform";
    details =
      "Differentiation in frequency is dominated by |x| exp(-a x²). Integration by parts gives F′(b)=-bF(b)/(2a); the Gaussian integral gives F(0)=sqrt(pi/a).";
    bound = "exp(-a x²) is integrable on each tail for a>0";
  } else {
    const p = coefficients(f[2], ring, 2);
    if (!p || p[1][0] || p[0][0] <= 0n || p[2][0] <= 0n) return;
    const radius = rationalSquareRoot(ratio(p[0], p[2]));
    if (!radius) return;
    const coeff = ratio(weight, times(p[2], radius)),
      c = literal(coeff);
    if (c === undefined) return;
    decay = times(radius, b[0] > 0n ? negate(b) : b);
    scale = same(coeff, one) ? "Pi" : ["Multiply", c, "Pi"];
    amplitudeSquared = times(coeff, coeff);
    piPower = one;
    theorem = "Cauchy cosine transform";
    details =
      "Fourier inversion of exp(-r |t|), whose unnormalized transform is 2r/(r²+x²), gives the full-line cosine integral. The positive denominator fixes r and its normalization.";
    bound =
      "the denominator is positive and its reciprocal is O(1/x²) on both tails";
  }
  const e = literal(decay);
  if (e === undefined) return;
  const value: Formula =
    decay[0] === 0n ? scale : ["Multiply", scale, ["Exp", e]];
  function assess(v: Formula): Verdict {
    const m = magnitude(v);
    if (
      !m ||
      !same(m.scaleSquared, amplitudeSquared) ||
      !same(m.pi, piPower) ||
      !same(m.exponential, decay)
    )
      return {
        status: "unchecked",
        reason:
          "The proposed constant has not been identified with the exact transform.",
        open: ["transform_value"],
      };
    return {
      status: "proven",
      reason: details,
      artifact: {
        theorem,
        frequency: format(b),
        absoluteConvergence: bound,
        lowerEndpoint: half ? "regular finite endpoint" : bound,
        upperEndpoint: bound,
        evenIntegrand: true,
        halfLine: half,
        scaleSquared: format(amplitudeSquared),
        piPower: format(piPower),
        exponential: format(decay),
      },
    };
  }
  return { value, assess };
}
