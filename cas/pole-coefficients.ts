// Specialize a LaurentPoleSum over Q without choosing numerical roots.
import {
  coefficients,
  format,
  add,
  multiply,
  gcdPoly,
  inverseMod,
  quotientRemainder,
  times,
  rational,
  one,
  zero,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import {
  polynomialDerivative,
  exactQuotient,
  normalizeFraction,
  subtractPolynomial,
} from "./hermite-rational.ts";
function taylorPolynomial(p: Polynomial, k: number): Polynomial {
  let choose = 1n;
  const c: Polynomial = [];
  for (let i = k; i < p.length; i++) {
    c.push(times(p[i], [choose, 1n]));
    choose = (choose * BigInt(i + 1)) / BigInt(i + 1 - k);
  }
  return c.length ? c : [zero];
}
export function specializePoles(
  numerator: readonly unknown[],
  denominator: readonly unknown[],
) {
  const [N, D] = normalizeFraction(
    coefficients(numerator),
    coefficients(denominator),
  );
  const { quotient, remainder } = quotientRemainder(N, D);
  const regular = [
    zero,
    ...quotient.map((c, i) => times(c, rational(1n, BigInt(i + 1)))),
  ];
  let repeated = gcdPoly(D, polynomialDerivative(D)),
    layer = exactQuotient(D, repeated);
  const poles: {
    multiplicity: number;
    roots: string[];
    principalCoefficients: string[][];
  }[] = [];
  for (let m = 1; layer.length > 1; m++) {
    const next = gcdPoly(layer, repeated),
      factor = exactQuotient(layer, next);
    layer = next;
    repeated = exactQuotient(repeated, next);
    if (factor.length === 1) continue;
    const mod = (f: Polynomial) => quotientRemainder(f, factor).remainder;
    const mul = (a: Polynomial, b: Polynomial) => mod(multiply(a, b));
    const tail = Array.from({ length: m }, (_, j) =>
      mod(taylorPolynomial(D, m + j)),
    );
    const inverse = inverseMod(tail[0], factor),
      series: Polynomial[] = [];
    for (let j = 0; j < m; j++) {
      let known: Polynomial = [zero];
      for (let i = 1; i <= j; i++)
        known = add(known, mul(tail[i], series[j - i]));
      const target = mod(taylorPolynomial(remainder, j));
      series.push(mul(inverse, subtractPolynomial(target, known)));
      const residual = mod(
        subtractPolynomial(add(known, mul(tail[0], series[j])), target),
      );
      if (residual.some((c) => c[0] !== 0n))
        throw Error("Principal coefficient failed exact replay");
    }
    poles.push({
      multiplicity: m,
      roots: factor.map(format),
      principalCoefficients: series.reverse().map((p) => p.map(format)),
    });
  }
  return { regularPrimitive: regular.map(format), poles };
}
