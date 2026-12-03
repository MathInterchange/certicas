import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const node = (
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
type Binomial = { constant: Formula; coefficient: Formula; exponent: Formula };

// Expand only the positive integer powers of the binomials. Each resulting
// moment retains the original x-dependent powers and their determinations.
export function literalBinomialMoments(
  parameters: readonly string[],
  z: Formula,
  n: Formula,
  first: Binomial,
  second: Binomial,
  outerPower: Formula,
  outerDegree: Formula,
  e: Formula,
  f: Formula,
  weight: Formula,
  weightDegree: Formula,
) {
  if (
    ![first, second].every(
      ({ exponent }) =>
        typeof exponent === "number" &&
        Number.isSafeInteger(exponent) &&
        exponent >= 1 &&
        exponent <= 16,
    )
  )
    return;
  let dummy = "Moment";
  while (parameters.includes(dummy)) dummy += "Z";
  const ring = new SparseRing([dummy, ...parameters], "lex");
  const binomial = (p: Binomial): Formula => [
    "Power",
    add(p.constant, mul(p.coefficient, dummy)),
    p.exponent,
  ];
  const base = mul(binomial(first), binomial(second));
  const common = same(z, outerPower);
  const blocks: {
    polynomial: Formula;
    extra: Formula;
    extraDegree: Formula;
  }[] = common
    ? [
        {
          polynomial: mul(base, add(e, mul(f, dummy))),
          extra: 1,
          extraDegree: 0,
        },
      ]
    : [
        { polynomial: mul(base, e), extra: 1, extraDegree: 0 },
        {
          polynomial: mul(base, f),
          extra: outerPower,
          extraDegree: outerDegree,
        },
      ];
  const entries: {
    coefficient: Formula;
    coeff: SparsePolynomial;
    degree: Formula;
    d: Formula;
    xMoment: Formula;
  }[] = [];
  for (const block of blocks) {
    const poly = expand(ring, block.polynomial);
    if (!poly) return;
    for (const k of new Set(poly.terms.map(([v]) => v[0]))) {
      const coeff = coefficientX(poly, k);
      const coefficient = polynomialFormula(coeff);
      if (coefficient === undefined) return;
      const zk: Formula = k === 0 ? 1 : k === 1 ? z : ["Power", z, k];
      const moment = mul(weight, mul(zk, block.extra));
      const degree = add(
        weightDegree,
        add(k === 0 ? 0 : mul(k, n), block.extraDegree),
      );
      const d = add(1, degree);
      const xMoment = mul("x", moment);
      entries.push({ coefficient, coeff, degree, d, xMoment });
    }
  }
  const terms = entries.map(
    ({ coefficient, d, xMoment }) =>
      [
        "Multiply",
        coefficient,
        [
          "Which",
          ["Equal", d, 0],
          mul(xMoment, ["Ln", ["Abs", "x"]]),
          "True",
          ["Divide", xMoment, d],
        ],
      ] as Formula,
  );
  const value = terms.reduce(add, 0);
  function assess(candidate: Formula): Verdict {
    const pending = new Set(entries);
    function verify(term: Formula): boolean {
      if (node(term, "Add", 2)) return verify(term[1]) && verify(term[2]);
      if (
        !node(term, "Multiply", 2) ||
        !node(term[2], "Which", 4) ||
        term[2][3] !== "True"
      )
        return false;
      const [, test, resonance, , regular] = term[2];
      if (
        !node(test, "Equal", 2) ||
        test[2] !== 0 ||
        !node(regular, "Divide", 2)
      )
        return false;
      const submitted = expand(ring, term[1]);
      // The internal polynomial variable cannot be a submitted coefficient.
      if (!submitted || JSON.stringify(term[1]).includes(JSON.stringify(dummy)))
        return false;
      for (const row of pending) {
        if (
          same(regular[1], row.xMoment) &&
          same(resonance, mul(row.xMoment, ["Ln", ["Abs", "x"]])) &&
          same(test[1], row.d) &&
          same(regular[2], row.d) &&
          submitted.equals(row.coeff)
        ) {
          pending.delete(row);
          return true;
        }
      }
      return false;
    }
    if (!(
      (entries.length === 0 ? candidate === 0 : verify(candidate)) &&
      pending.size === 0
    ))
      return {
        status: "unchecked",
        reason:
          "The finite expansion or one of its regular and resonant moments differs from the original integrand.",
        open: ["finite_monomial_moments"],
      };
    return {
      status: "proven",
      reason:
        "Exact polynomial expansion gives the coefficients of the original powers. Each moment M is homogeneous under positive dilation on either admitted ray. If its degree is δ, the derivative of x M is (1+δ) M; at δ=−1 the derivative of x M log|x| is M. A zero scale gives a constant zero or a zeroth power. At an admitted origin every original exponent of x is nonnegative, so no resonance occurs and the difference quotient tends to the value of the moment there.",
      artifact: {
        base: z,
        weight,
        moments: entries.map(({ coefficient, degree, xMoment }) => ({
          coefficient,
          degree,
          xMoment,
        })),
        resonance: "one constant per connected component",
      },
    };
  }
  return { value, assess };
}
