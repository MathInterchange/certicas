// Finite binomial convolution and two convergent infinite products.
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { literal, type Formula } from "./logarithmic.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  rational,
  one,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const is = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const pi = new SparseRing(["Pi"], "lex");
function product(command: Formula) {
  if (!is(command, "Product", 2) || !is(command[2], "Tuple", 3)) return;
  const [, n, s, limit] = command[2];
  if (
    typeof n !== "string" ||
    n === "Pi" ||
    typeof s !== "number" ||
    !Number.isSafeInteger(s) ||
    s < 1 ||
    s > 128 ||
    limit !== "PositiveInfinity"
  )
    return;
  const f = command[1],
    ring = new SparseRing([n], "lex"),
    square = ring.generator(n).pow(2);
  const equals = (v: Formula, p: typeof square) =>
    expand(ring, v)?.equals(p) === true;
  let coefficient: Rational = one,
    wallis = false,
    argument: string;
  if (
    is(f, "Subtract", 2) &&
    f[1] === 1 &&
    is(f[2], "Divide", 2) &&
    typeof f[2][1] === "number" &&
    Number.isSafeInteger(f[2][1]) &&
    f[2][1] > 0 &&
    equals(f[2][2], square)
  ) {
    const d = rationalSquareRoot(rational(BigInt(f[2][1])));
    if (!d || d[1] !== 1n || d[0] >= BigInt(s)) return;
    for (let j = 1n; j <= d[0]; j++)
      coefficient = times(
        coefficient,
        rational(BigInt(s) - j, BigInt(s) - 1n + j),
      );
    argument =
      "Factor each term as (n−d)(n+d)/n². Cancellation in the finite product leaves endpoint factorial ratios. The upper ratio is a finite product of terms tending to one; the lower ratio gives the stated rational value.";
  } else if (
    is(f, "Divide", 2) &&
    equals(f[1], square.scale([4n, 1n])) &&
    equals(f[2], square.scale([4n, 1n]).sub(ring.constant(1)))
  ) {
    wallis = true;
    coefficient = rational(1n, 2n);
    for (let j = 1n; j < BigInt(s); j++)
      coefficient = times(coefficient, rational(4n * j * j - 1n, 4n * j * j));
    argument =
      "The recurrence for the sine-power integrals on [0,pi/2] and the adjacent even/odd squeeze give Wallis's product. Divide by the finite nonzero prefix to move the start index.";
  } else return;
  const scalar = literal(coefficient);
  if (scalar === undefined) return;
  const value: Formula = wallis ? ["Multiply", scalar, "Pi"] : scalar;
  const expected = expand(pi, value)!;
  function assess(v: Formula): Verdict {
    const p = expand(pi, v);
    if (!p?.equals(expected))
      return {
        status: "unchecked",
        reason: "The proposed value has not been equated to the exact limit.",
        open: ["product_limit_value"],
      };
    return {
      status: "proven",
      reason: argument,
      artifact: {
        from: s,
        positiveFactors: true,
        convergence:
          "All factors are positive and differ from one by O(n^-2), so their logarithms have an absolutely convergent tail.",
        coefficient: coefficient.map(String),
        wallis,
      },
    };
  }
  return { value, assess };
}
type Source = {
  command?: Formula;
  domains?: Record<string, string>;
  premises?: Formula[];
};
export function combinatorialSeries(source: Source) {
  const command = source.command;
  if (!command) return;
  const p = product(command);
  if (p) return p;
  if (!is(command, "Sum", 2) || !is(command[2], "Tuple", 3)) return;
  const [, k, lo, n] = command[2],
    term = command[1];
  if (
    typeof k !== "string" ||
    typeof n !== "string" ||
    n === k ||
    lo !== 0 ||
    source.domains?.[n] !== "integer" ||
    !same(term, ["Power", ["Binomial", n, k], 2])
  )
    return;
  const i =
    source.premises?.findIndex(
      (v) =>
        same(v, ["GreaterEqual", n, 0]) ||
        same(v, ["Greater", n, 0]) ||
        same(v, ["Greater", n, -1]),
    ) ?? -1;
  if (i < 0) return;
  const value: Formula = ["Binomial", ["Multiply", 2, n], n];
  function assess(v: Formula): Verdict {
    const ring = new SparseRing([n as string], "lex");
    if (
      is(v, "Binomial", 2) &&
      v[2] === n &&
      expand(ring, v[1])?.equals(ring.generator(n as string).scale([2n, 1n]))
    )
      return {
        status: "proven",
        used: ["premise-" + (i + 1)],
        reason:
          "Take the degree-n coefficient of (1+z)^n(1+z)^n. The Cauchy product and binomial symmetry give the sum of squares, while the combined power gives the central binomial coefficient.",
        artifact: {
          range: [0, n],
          identity: "binomial convolution",
          upperIndex: n,
        },
      };
    return {
      status: "unchecked",
      reason: "The proposed binomial coefficient remains to be identified.",
      open: ["finite_sum_identity"],
    };
  }
  return { value, assess };
}
