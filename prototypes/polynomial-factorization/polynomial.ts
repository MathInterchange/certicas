// Dense polynomials in Q[x], in ascending order of degree.
import { gcd } from "../integer-factorization/math.ts";

export type Rational = readonly [bigint, bigint];
export type Polynomial = Rational[];
export const maxDegree = 64;
export const zero: Rational = [0n, 1n];
export const one: Rational = [1n, 1n];

export function rational(n: bigint, d = 1n): Rational {
  if (d === 0n) throw RangeError("Zero denominator");
  const divisor = gcd(n, d) * (d < 0n ? -1n : 1n);
  return [n / divisor, d / divisor];
}

export function parseCoefficient(value: unknown): Rational {
  if (typeof value === "bigint") return [value, 1n];
  if (typeof value === "number" && Number.isSafeInteger(value))
    return [BigInt(value), 1n];
  if (typeof value !== "string" || !/^-?\d+(\/-?\d+)?$/.test(value)) {
    throw TypeError(
      'Use an integer or an exact fraction such as "-5/7"; quote large integers',
    );
  }
  const [n, d = "1"] = value.split("/");
  return rational(BigInt(n), BigInt(d));
}

export function format([n, d]: Rational): string {
  return d === 1n ? String(n) : n + "/" + d;
}

export function plus(a: Rational, b: Rational): Rational {
  return rational(a[0] * b[1] + b[0] * a[1], a[1] * b[1]);
}

export function times(a: Rational, b: Rational): Rational {
  return rational(a[0] * b[0], a[1] * b[1]);
}

function trim(p: Polynomial): Polynomial {
  while (p.length > 1 && p[p.length - 1][0] === 0n) p.pop();
  return p;
}

export function coefficients(values: unknown): Polynomial {
  return boundedCoefficients(values, maxDegree);
}
export function boundedCoefficients(
  values: unknown,
  degreeLimit: number,
): Polynomial {
  if (
    !Array.isArray(values) ||
    !values.length ||
    values.length > degreeLimit + 1
  ) {
    throw RangeError(
      "Expected 1 to " +
        (degreeLimit + 1) +
        " coefficients in ascending degree",
    );
  }
  return trim(values.map(parseCoefficient));
}

export function add(a: Polynomial, b: Polynomial): Polynomial {
  return trim(
    Array.from({ length: Math.max(a.length, b.length) }, (_, i) =>
      plus(a[i] ?? zero, b[i] ?? zero),
    ),
  );
}

export function multiply(a: Polynomial, b: Polynomial): Polynomial {
  const size = a.length + b.length - 1;
  if (size > maxDegree + 1) throw RangeError("Intermediate degree exceeds 64");
  const p: Polynomial = Array(size).fill(zero);
  for (const [i, x] of a.entries()) {
    for (const [j, y] of b.entries()) p[i + j] = plus(p[i + j], times(x, y));
  }
  return trim(p);
}

export function evaluate(p: Polynomial, x: bigint): Rational {
  return p.reduceRight((v, c) => plus(times(v, [x, 1n]), c), zero);
}

export function quotientRemainder(input: Polynomial, divisor: Polynomial) {
  if (!divisor.length || !divisor.at(-1)![0])
    throw RangeError("Expected a nonzero normalized divisor");
  let remainder = input;
  const quotient: Polynomial = Array(
    Math.max(1, input.length - divisor.length + 1),
  ).fill(zero);
  const [n, d] = divisor.at(-1)!;
  while (
    remainder.length >= divisor.length &&
    !(remainder.length === 1 && !remainder[0][0])
  ) {
    const k = remainder.length - divisor.length;
    const c = times(remainder.at(-1)!, rational(d, n));
    quotient[k] = c;
    remainder = add(
      remainder,
      multiply([...Array(k).fill(zero), [-c[0], c[1]]], divisor),
    );
  }
  return { quotient, remainder };
}

export function gcdPoly(a: Polynomial, b: Polynomial) {
  while (!(b.length === 1 && !b[0][0]))
    [a, b] = [b, quotientRemainder(a, b).remainder];
  const [n, d] = a.at(-1)!;
  if (!n) return [zero];
  const factor = rational(d, n);
  return a.map((c) => times(c, factor));
}
export function inverseMod(a: Polynomial, b: Polynomial) {
  let r = b,
    s = a,
    u = [zero],
    v = [one];
  while (!(s.length === 1 && !s[0][0])) {
    const { quotient: q, remainder: n } = quotientRemainder(r, s);
    [r, s] = [s, n];
    [u, v] = [
      v,
      add(
        u,
        multiply(q, v).map(([n, d]) => [-n, d]),
      ),
    ];
  }
  if (r.length !== 1 || !r[0][0])
    throw RangeError("Noninvertible coordinate denominator");
  return quotientRemainder(
    u.map((c) => times(c, rational(r[0][1], r[0][0]))),
    b,
  ).remainder;
}
