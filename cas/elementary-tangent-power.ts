// For |tan(theta)| = u^q, the positive-coordinate moment is the rational
// integral of q*u^(p+q-1)/(1+u^(2q)). Its simple poles come in conjugate pairs.
import type { Formula } from "./logarithmic.ts";
import type { Rational } from "../prototypes/polynomial-factorization/polynomial.ts";
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
export function elementaryTangentPower(u: Formula, degree: Rational) {
  const [p, q] = degree;
  if (q < 2n || q > 12n || p < -128n || p > 128n) return;
  const N = Number(2n * q),
    sourceDegree = Number(p + q - 1n);
  let index = sourceDegree,
    sign = 1,
    part: Formula = 0;
  while (index < 0 || index >= N) {
    const n = index < 0 ? index : index - N;
    const monomial: Formula =
      n === -1 ? ["Ln", u] : ["Divide", ["Power", u, n + 1], n + 1];
    part = add(part, mul(sign * Number(q), monomial));
    index += index < 0 ? N : -N;
    sign = -sign;
  }
  // rho is a root of z^N+1, so the residue of q*z^index/(z^N+1)
  // is rho^(index-N+1)/2. Subtract the value at zero in each atan term.
  for (let j = 0; j < N / 2; j++) {
    const angle: Formula = ["Divide", mul(2 * j + 1, "Pi"), N],
      c: Formula = ["Cos", angle],
      s: Formula = ["Sin", angle];
    const k = index - N + 1,
      real: Formula = k === 0 ? 1 : ["Cos", mul(k, angle)],
      imaginary: Formula = k === 0 ? 0 : ["Sin", mul(k, angle)];
    const difference = sub(u, c),
      norm = add(["Power", difference, 2], ["Power", s, 2]);
    const logarithm: Formula = mul(["Divide", real, 2], ["Ln", norm]);
    const arc =
      imaginary === 0
        ? 0
        : mul(
            imaginary,
            sub(
              ["Arctan", ["Divide", difference, s]],
              ["Arctan", ["Divide", ["Negate", c], s]],
            ),
          );
    part = add(part, mul(sign, arc === 0 ? logarithm : sub(logarithm, arc)));
  }
  return {
    value: part,
    denominatorDegree: N,
    sourceDegree,
    reducedDegree: index,
  };
}
