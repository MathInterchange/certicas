import type { Formula } from "./logarithmic.ts";
import { numberValue } from "./logarithmic.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { realHalfPower } from "./quadratic-radical.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const op = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : op("Add", a, b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : op("Multiply", a, b);
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : op("Divide", a, b);
const neg = (a: Formula): Formula =>
  typeof a === "number" ? -a : ["Negate", a];
const rat = (n: number, d: number) =>
  numberValue(rational(BigInt(n), BigInt(d)));
const pow = (a: Formula, e: Formula): Formula =>
  e === 1 ? a : op("Power", a, e);
const choose = (h: string, a: Formula, yes: Formula, no: Formula): Formula =>
  typeof a === "number"
    ? (h === "Greater" ? a > 0 : a === 0)
      ? yes
      : no
    : ["Which", op(h, a, 0), yes, "True", no];
function factors(f: Formula): Formula[] {
  return typeof f === "object" && f[0] === "Multiply" && f.length === 3
    ? [...factors(f[1]), ...factors(f[2])]
    : [f];
}
export function binomialGauss(input: Formula, parameters: readonly string[]) {
  const num =
    typeof input === "object" && input.length === 3 && input[0] === "Divide";
  const terms = num
    ? [...factors(input[1]), ...factors(input[2]).map((t) => pow(t, -1))]
    : factors(input);
  const ring = new SparseRing(["x", ...parameters], "lex"),
    X = ring.generator("x");
  let Q = ring.constant(1),
    P = ring.constant(1),
    twice: number | undefined;
  const premises: {
    id: string;
    expression: ReturnType<typeof mathExpression>;
  }[] = [];
  for (const f of terms) {
    const w = realHalfPower(f);
    if (!w) {
      const coeff = expand(ring, f);
      if (!coeff) return;
      P = P.mul(coeff);
      continue;
    }
    const poly = expand(ring, w.Q);
    if (!poly || (twice !== undefined && twice !== w.twice)) return;
    if (poly.terms[0]?.[0][0] === 0) return;
    const guard = mathExpression(
      op(w.strict ? "Greater" : "GreaterEqual", w.Q, 0),
    );
    if (!premises.some((p) => p.expression.source.text === guard.source.text))
      premises.push({
        id: "radical-domain-" + (premises.length + 1),
        expression: guard,
      });
    twice = w.twice;
    Q = Q.mul(poly);
  }
  if (twice === undefined || !P.terms.length || Math.abs(twice) > 13) return;
  const n = Q.terms[0]?.[0][0],
    D = P.terms[0][0][0];
  if (!n || n > 32 || D > 16 || Q.terms.some(([e]) => e[0] !== 0 && e[0] !== n))
    return;
  const A = coefficientX(Q, 0),
    B = coefficientX(Q, n);
  const [a, b, Qf] = [A, B, Q].map((p) => polynomialFormula(p));
  if (a === undefined || b === undefined || Qf === undefined) return;
  const xn = pow("x", n),
    bx = mul(b, xn),
    p = rat(twice, 2),
    p1 = rat(twice + 2, 2);
  const z = div(Qf, bx),
    weight = pow(Qf, p);
  let F: Formula = 0;
  const moments: {
    power: number;
    coefficient: Formula;
    q: Formula;
    pPlusQ: Formula;
    elementary: boolean;
  }[] = [];
  for (let i = 0; i <= D; i++) {
    const c = polynomialFormula(coefficientX(P, i));
    if (c === undefined) return;
    if (c === 0) continue;
    const q = rat(i + 1, n),
      pq = rat(2 * (i + 1) + n * twice, 2 * n),
      x1 = pow("x", i + 1);
    // For rational exponents and a*b != 0, Chebyshev's theorem tests
    // p, q and p+q for integrality, independently for each monomial.
    moments.push({
      power: i,
      coefficient: c,
      q,
      pPlusQ: pq,
      elementary: [p, q, pq].some(Number.isInteger),
    });
    const H = (alpha: Formula, beta: Formula, z: Formula): Formula => [
      "Hypergeometric2F1",
      alpha,
      beta,
      add(beta, 1),
      z,
    ];
    const inside = div(
      mul(mul(x1, pow(a, p)), H(neg(p), q, neg(div(bx, a)))),
      i + 1,
    );
    // When a<0, b*x^n>0 at all admitted points. Expand about the zero on
    // this same real ray. The factor x^(i+1)(-a/(b*x^n))^q is constant.
    const outside = div(
      mul(
        mul(mul(mul(x1, pow(div(neg(a), bx), q)), pow(neg(a), p)), pow(z, p1)),
        H(add(pq, 1), p1, z),
      ),
      mul(n, p1),
    );
    const degree = rat(2 * (i + 1) + n * twice, 2);
    const centered = mul(
      mul(x1, weight),
      degree === 0 ? div(["Ln", pow("x", 2)], 2) : div(1, degree),
    );
    const flat = div(mul(x1, weight), i + 1);
    F = add(
      F,
      mul(
        c,
        choose(
          "Equal",
          b,
          flat,
          choose("Equal", a, centered, choose("Greater", a, inside, outside)),
        ),
      ),
    );
  }
  const value = F;
  const expected = JSON.stringify(value);
  function assess(v: Formula): Verdict {
    if (
      JSON.stringify(v) !== expected ||
      !A.add(B.mul(X.pow(n))).equals(Q)
    )
      return {
        status: "unchecked",
        open: ["binomial_gauss_derivative"],
        reason:
          "The binomial input, moment or choice of real interval is unresolved.",
      };
    return {
      status: "proven",
      used: premises.map((v) => v.id),
      reason:
        "Each coefficient of the binomial series integrates with degree (i+1)/n. The Gauss derivative identity continues the interior primitive for z<1. For a negative constant term, z=(a+b xⁿ)/(b xⁿ) belongs to [0,1) and the beta differential gives the exterior primitive. Continuity extends admitted endpoint derivatives. The monomial and constant degeneracies are integrated separately.",
      artifact: {
        radicand: Qf,
        n,
        p,
        moments,
        chebyshev:
          "For each nonzero monomial and a*b≠0 the primitive is elementary exactly when p, q, or p+q is integral, with q=(i+1)/n.",
      },
    };
  }
  return {
    method: "real binomial differential with Gauss primitive",
    value: (): Formula => JSON.parse(expected),
    premises,
    assess,
  };
}
