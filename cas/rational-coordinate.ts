// Exact arithmetic in the univariate coordinate field Q(t).
import {
  add,
  multiply,
  zero,
  one,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { normalizeFraction } from "./hermite-rational.ts";
export type Fraction = [Polynomial, Polynomial];
export const constant = (n: bigint): Fraction => [[[n, 1n]], [one]];
export const T: Fraction = [[zero, one], [one]];
export const product = ([n, d]: Fraction, [a, b]: Fraction) =>
  normalizeFraction(multiply(n, a), multiply(d, b));
export const negative = ([n, d]: Fraction): Fraction => [
  n.map(([a, b]) => [-a, b]),
  d,
];
export const sum = ([n, d]: Fraction, [a, b]: Fraction) =>
  normalizeFraction(add(multiply(n, b), multiply(d, a)), multiply(d, b));
export const quotient = (a: Fraction, [n, d]: Fraction) => product(a, [d, n]);
export function power(a: Fraction, n: number): Fraction {
  let ans = constant(1n);
  for (let i = 0; i < Math.abs(n); i++) ans = product(ans, a);
  return n < 0 ? quotient(constant(1n), ans) : ans;
}
