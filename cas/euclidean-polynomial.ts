import {
  add,
  multiply,
  quotientRemainder,
  one,
  zero,
  times,
  rational,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
// The extended Euclidean algorithm proposes coefficients U,V; final checks
// replay divisibility and the Bezout identity over Q without Euclidean steps.
export function euclideanGCD(command: Formula) {
  if (
    !Array.isArray(command) ||
    command[0] !== "PolynomialGCD" ||
    command.length !== 4 ||
    typeof command[3] !== "string"
  )
    return;
  const ring = new SparseRing([command[3]], "lex"),
    z = (p: Polynomial) => p.length === 1 && p[0][0] === 0n;
  function dense(f: Formula) {
    const p = expand(ring, f);
    if (!p) return;
    const degree = p.terms[0]?.[0][0] ?? 0;
    if (degree > 64) return;
    const v: Polynomial = Array(degree + 1).fill(zero);
    for (const [[i], c] of p.terms) v[i] = c;
    return v;
  }
  const A = dense(command[1]),
    B = dense(command[2]);
  if (!A || !B || (z(A) && z(B))) return;
  const sub = (a: Polynomial, b: Polynomial) =>
    add(
      a,
      b.map(([n, d]) => [-n, d]),
    );
  let a = A,
    b = B,
    u: Polynomial = [one],
    v: Polynomial = [zero],
    u1: Polynomial = [zero],
    v1: Polynomial = [one];
  while (!z(b)) {
    const { quotient: q, remainder: r } = quotientRemainder(a, b);
    [a, b] = [b, r];
    [u, u1] = [u1, sub(u, multiply(q, u1))];
    [v, v1] = [v1, sub(v, multiply(q, v1))];
  }
  const [n, d] = a[a.length - 1],
    unit = rational(d, n);
  const monic = a.map((c) => times(c, unit));
  u = u.map((c) => times(c, unit));
  v = v.map((c) => times(c, unit));
  const value = polynomialFormula(
    ring.fromTerms(monic.map((q, i) => [[i], q.join("/")])),
  );
  if (value === undefined) return;
  function assess(candidate: Formula): Verdict {
    const g = dense(candidate);
    if (
      !g ||
      z(g) ||
      g.at(-1)![0] !== g.at(-1)![1] ||
      !z(quotientRemainder(A!, g).remainder) ||
      !z(quotientRemainder(B!, g).remainder) ||
      !z(sub(add(multiply(u, A!), multiply(v, B!)), g))
    )
      return {
        status: "unchecked",
        reason: "Monicity, divisibility, or the Bezout identity remains open.",
        open: ["monic_gcd"],
      };
    return {
      status: "proven",
      reason:
        "The submitted monic polynomial divides both inputs, and its Bezout representation is a polynomial identity.",
      artifact: {
        ring: "QQ",
        variable: ring.variables[0],
        bezout: [u, v].map((p) => p.map((q) => q.join("/"))),
      },
    };
  }
  return { value, assess };
}
