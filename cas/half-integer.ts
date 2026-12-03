import { slopeOf } from "./affine-power.ts";
import { literal, type Formula } from "./logarithmic.ts";
import {
  differentiateX,
  expand,
  polynomialFormula,
  polynomialPrimitive,
} from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import {
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

function node(
  f: Formula,
  name: string,
  arity: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === name && f.length === arity + 1;
}
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);

export function halfIntegerQuotient(
  input: Formula,
  parameters: readonly string[],
) {
  if (!node(input, "Divide", 2) || !node(input[2], "Power", 2)) return;
  const [, base, exponent] = input[2];
  const n =
    node(exponent, "Divide", 2) && exponent[2] === 2
      ? exponent[1]
      : typeof exponent === "number"
        ? 2 * exponent
        : undefined;
  if (
    typeof n !== "number" ||
    !Number.isSafeInteger(n) ||
    n % 2 !== 1 ||
    n > 127
  )
    return;
  const twiceExponent: number = n;
  const slope = slopeOf(base, parameters);
  if (slope === undefined) return;
  const ring = new SparseRing(["x", ...parameters], "lex");
  const numerator = input[1],
    denominator = input[2];
  const p = expand(ring, numerator),
    g = expand(ring, base),
    s = expand(ring, slope);
  if (!p || !g || !s) return;
  const degree = Math.max(0, ...p.terms.map(([v]) => v[0]));
  if (degree > 12) return;
  const k = degree + 1,
    beta = rational(BigInt(2 - n), 2n);
  const radical: Formula = ["Power", base, literal(beta)!];
  const divisor: Formula = ["Power", slope, k],
    flat: Formula = ["Equal", slope, 0];
  function value(): Formula | undefined {
    // Repeated integration by parts terminates when the polynomial derivative vanishes.
    let r = ring.constant(0),
      derivative = p!,
      coefficient: Rational = [1n, 1n];
    for (let j = 0; j <= degree; j++) {
      coefficient = times(
        coefficient,
        rational(j === 0 ? 2n : -2n, BigInt(2 * j + 2 - twiceExponent)),
      );
      r = r.add(
        derivative
          .mul(g!.pow(j))
          .mul(s!.pow(degree - j))
          .scale(coefficient),
      );
      derivative = differentiateX(derivative);
    }
    const polynomial = polynomialFormula(r);
    if (polynomial === undefined) return;
    const regular: Formula = [
      "Divide",
      ["Multiply", radical, polynomial],
      divisor,
    ];
    if (slope === 1) return regular;
    const primitive = polynomialPrimitive(numerator, parameters)?.value();
    if (primitive !== undefined)
      return [
        "Which",
        flat,
        ["Divide", primitive, denominator],
        "True",
        regular,
      ];
  }
  function assess(candidate: Formula): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason:
        "The candidate has an unresolved derivative on the positive-base domain.",
      open: [id],
    });
    let regular = candidate;
    if (slope !== 1) {
      if (
        !node(candidate, "Which", 4) ||
        !same(candidate[1], flat) ||
        candidate[3] !== "True" ||
        !node(candidate[2], "Divide", 2) ||
        !same(candidate[2][2], denominator)
      )
        return open("zero_slope_branch");
      const flatPolynomial = expand(ring, candidate[2][1]);
      if (!flatPolynomial || !differentiateX(flatPolynomial).equals(p!))
        return open("constant_denominator_derivative");
      regular = candidate[4];
    }
    if (
      !node(regular, "Divide", 2) ||
      !same(regular[2], divisor) ||
      !node(regular[1], "Multiply", 2) ||
      !same(regular[1][1], radical)
    )
      return open("nonzero_slope_branch");
    const r = expand(ring, regular[1][2]);
    if (!r) return open("polynomial_coefficient");
    // For F = g^beta R / s^k, compare the two polynomials after
    // cancelling g^(beta-1) and clearing the nonzero slope denominator.
    const lhs = g!.mul(differentiateX(r)).add(s!.mul(r).scale(beta));
    if (!lhs.equals(s!.pow(k).mul(p!))) return open("derivative_identity");
    return {
      status: "proven",
      used: ["positive-base"],
      reason:
        "The original denominator requires a positive affine base. The product and chain rules give the input after an exact polynomial identity on the nonzero-slope branch. A zero slope makes the original denominator constant.",
      artifact: {
        base,
        slope,
        raisedExponent: literal(beta),
        slopePower: k,
        identity: "g R' + beta s R = s^k P",
        coefficients: lhs.toJSON(),
        zeroSlope: slope !== 1,
      },
    };
  }
  return {
    base,
    value() {
      try {
        return value();
      } catch (error) {
        if (!(error instanceof RangeError)) throw error;
      }
    },
    assess(candidate: Formula): Verdict {
      try {
        return assess(candidate);
      } catch (error) {
        if (!(error instanceof RangeError)) throw error;
        return {
          status: "unchecked",
          reason:
            "Polynomial verification exceeded its exact arithmetic budget.",
          open: ["bounded_polynomial_identity"],
        };
      }
    },
  };
}
