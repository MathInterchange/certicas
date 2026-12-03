import { SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { literal, type Formula } from "./logarithmic.ts";
import {
  plus,
  times,
  rational,
  one,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
function call(
  v: Formula,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] {
  return Array.isArray(v) && v.length === n + 1 && v[0] === h;
}
const pi = new SparseRing(["Pi"], "lex");
function exactPi(value: Formula, candidate: Formula) {
  const a = expand(pi, value),
    b = expand(pi, candidate);
  return !!a && !!b && a.equals(b);
}
function factorial(n: number) {
  let p = 1n;
  for (let k = 2; k <= n; k++) p *= BigInt(k);
  return p;
}
function evenZeta(s: number): Rational {
  // B_n = -sum_{j<n} binom(n+1,j) B_j / (n+1), starting with B_0=1.
  const B = [one];
  for (let n = 1; n <= s; n++) {
    let total = zero,
      c = 1n;
    for (let j = 0; j < n; j++) {
      total = plus(total, times([c, 1n], B[j]));
      c = (c * BigInt(n + 1 - j)) / BigInt(j + 1);
    }
    B.push(times(total, rational(-1n, BigInt(n + 1))));
  }
  const [n, d] = B[s];
  return rational(
    (s % 4 === 0 ? -1n : 1n) * 2n ** BigInt(s - 1) * n,
    d * factorial(s),
  );
}
function linearRate(f: Formula, x: string) {
  const R = new SparseRing([x], "lex"),
    p = expand(R, f);
  if (!p || p.terms.length !== 1 || p.terms[0][0][0] !== 1) return;
  return p.terms[0][1];
}
function checked(
  value: Formula,
  match: (v: Formula) => boolean,
  artifact: Record<string, unknown>,
) {
  return {
    value,
    assess(v: Formula): Verdict {
      return match(v)
        ? {
            status: "proven",
            reason:
              "The submitted exact value satisfies the stated analytic identity and its convergence conditions.",
            artifact,
          }
        : {
            status: "unchecked",
            reason:
              "Equality of the candidate to the checked analytic value remains open.",
            open: ["exact_value_identity"],
          };
    },
  };
}
export function definiteMoment(command: Formula) {
  if (!(call(command, "Integrate", 2) || call(command, "Sum", 2))) return;
  const [, f, bounds] = command;
  if (
    !call(bounds, "Tuple", 3) ||
    typeof bounds[1] !== "string" ||
    bounds[3] !== "PositiveInfinity"
  )
    return;
  const x = bounds[1],
    sum = command[0] === "Sum";
  if ((sum ? bounds[2] !== 1 : bounds[2] !== 0) || !call(f, "Divide", 2))
    return;
  const [, P, Q] = f;
  if (
    !sum &&
    Q === x &&
    call(P, "Subtract", 2) &&
    call(P[1], "Exp", 1) &&
    call(P[2], "Exp", 1)
  ) {
    const ar = linearRate(P[1][1], x),
      br = linearRate(P[2][1], x);
    if (!ar || !br || ar[0] >= 0n || br[0] >= 0n) return;
    const ratio = rational(br[0] * ar[1], br[1] * ar[0]),
      argument = literal(ratio);
    if (argument === undefined) return;
    const value: Formula = argument === 1 ? 0 : ["Ln", argument];
    return checked(
      value,
      (v) =>
        argument === 1
          ? exactPi(0, v)
          : call(v, "Ln", 1) && exactPi(argument, v[1]),
      {
        theorem: "Frullani exponential difference",
        rates: [ar, br].map(([n, d]) => [-n, d].map(String)),
        lowerLimit:
          "The divided exponential difference tends to the finite difference of the positive rates.",
        upperLimit:
          "Both positive rates give exponential domination on [1,infinity).",
        evaluation:
          "Write the quotient as the oriented rate integral of exp(-t x). Tonelli on the ordered rate interval gives the oriented integral of 1/t.",
      },
    );
  }
  let s: number,
    scale = one;
  if (sum) {
    if (
      P !== 1 ||
      !call(Q, "Power", 2) ||
      Q[1] !== x ||
      typeof Q[2] !== "number"
    )
      return;
    s = Q[2];
  } else {
    if (!call(Q, "Subtract", 2) || Q[2] !== 1 || !call(Q[1], "Exp", 1)) return;
    const rate = linearRate(Q[1][1], x);
    if (!rate || rate[0] <= 0n) return;
    const m =
      P === x
        ? 1
        : call(P, "Power", 2) && P[1] === x && typeof P[2] === "number"
          ? P[2]
          : NaN;
    s = m + 1;
    if (!Number.isInteger(s) || s < 2 || s > 12 || s % 2) return;
    scale = rational(factorial(m) * rate[1] ** BigInt(s), rate[0] ** BigInt(s));
  }
  if (!Number.isInteger(s) || s < 2 || s > 12 || s % 2) return;
  const c = times(evenZeta(s), scale);
  const value = polynomialFormula(pi.fromTerms([[[s], c.join("/")]]));
  if (value === undefined) return;
  return checked(value, (v) => exactPi(value, v), {
    evenExponent: s,
    piCoefficient: c.map(String),
    theorem: "Euler even-zeta formula with Bernoulli recurrence",
    ...(sum
      ? { convergence: "Positive p-series with exponent greater than one." }
      : {
          regularity:
            "The positive exponential denominator is nonzero on (0,infinity).",
          lowerLimit:
            "At zero the integrand is asymptotic to x^(s-2) divided by the positive rate.",
          upperLimit:
            "Polynomial times exponential decay is integrable at infinity.",
          evaluation:
            "Expand the positive geometric series and apply Tonelli. Each exponential moment equals (s-1)! divided by (k times rate)^s.",
        }),
  });
}
