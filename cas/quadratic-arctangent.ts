import {
  add,
  format,
  multiply,
  one,
  plus,
  quotientRemainder,
  rational,
  times,
  zero,
  type Polynomial,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Scalar } from "../prototypes/polynomial-factorization/rings.ts";
import {
  checkLogs,
  literal,
  polePremises,
  polynomial,
  proposeLogs,
  type RationalProblem,
  type Formula,
} from "./logarithmic.ts";
import { realRadical } from "./real-radical.ts";
import type { Verdict } from "./trace.ts";

const neg = (a: Rational): Rational => [-a[0], a[1]];
const sub = (a: Rational, b: Rational) => plus(a, neg(b));
const div = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const product = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const sum = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];

export function quadraticArctangent(problem: RationalProblem) {
  if (problem.rest.length !== 3) return;
  const { p, d, rest } = problem;
  const c = div(rest[0], rest[2]),
    b = div(rest[1], rest[2]);
  const delta = sub(times([4n, 1n], c), times(b, b)),
    radical = realRadical(delta);
  if (!radical) return;
  const { s, coeff, constant, affine, expression } = radical;
  const q = [c, b, one],
    { quotient: M, remainder } = quotientRemainder(d, q);
  if (remainder.length !== 1 || remainder[0][0]) return;
  const cExpr = literal(c),
    bExpr = literal(b);
  if (cExpr === undefined || bExpr === undefined) return;
  const quad = sum(
    sum(["Power", "x", 2], bExpr === 0 ? 0 : product(bExpr, "x")),
    cExpr,
  );
  // Solve M (U x + V) = P modulo Q, where D = M Q and deg Q = 2.
  const [m0, m1 = zero] = quotientRemainder(M, q).remainder;
  const [p0, p1 = zero] = quotientRemainder(p, q).remainder;
  const t = sub(m0, times(b, m1)),
    det = plus(times(m0, t), times(c, times(m1, m1)));
  if (!det[0]) return;
  const U = div(sub(times(m0, p1), times(m1, p0)), det);
  const V = div(plus(times(t, p0), times(c, times(m1, p1))), det);

  function value(): Formula | undefined {
    let result = proposeLogs(problem, true);
    if (result === undefined) return;
    const log = literal(times(U, [1n, 2n]));
    const weight = expression(
      coeff(sub(times([2n, 1n], V), times(b, U))).div(s),
    );
    if (log === undefined || weight === undefined) return;
    if (log !== 0) result = sum(result, product(log, ["Ln", quad]));
    if (weight !== 0) {
      const slope = expression(coeff([2n, 1n]).div(s)),
        offset = expression(coeff(b).div(s));
      if (slope === undefined || offset === undefined) return;
      result = sum(
        result,
        product(weight, ["Arctan", sum(product(slope, "x"), offset)]),
      );
    }
    return result;
  }
  function assess(candidate: Formula): Verdict {
    const recognized: { term: Formula; cleared: string[] }[] = [];
    let known: Polynomial = [zero];
    // A scaled arctangent has derivative k v/(1+(u+v x)^2).
    // A scaled log(k Q) has derivative Q'/Q times its outer scalar.
    function cleared(f: Formula, scale: Scalar): Polynomial | undefined {
      if (typeof f !== "object") return;
      const [op, l, r] = f;
      if (op === "Multiply" && f.length === 3) {
        for (const [a, t] of [
          [l, r],
          [r, l],
        ]) {
          const k = constant(a);
          if (k) return cleared(t, scale.mul(k));
        }
      }
      if (op === "Divide" && f.length === 3) {
        const k = constant(r);
        if (k && !k.equals(0)) return cleared(l, scale.div(k));
      }
      if (op === "Negate" && f.length === 2) return cleared(l, scale.neg());
      if (op === "Arctan" && f.length === 2) {
        const arg = affine(l);
        if (!arg) return;
        const [u, v] = arg;
        if (v.equals(0)) return;
        const v2 = v.mul(v);
        if (
          !u
            .mul(u)
            .add(1)
            .equals(v2.mul(coeff(c))) ||
          !u
            .mul(v)
            .mul(2)
            .equals(v2.mul(coeff(b)))
        )
          return;
        const k = scale.div(v);
        if (k.b[0]) return;
        return multiply([k.a], M);
      }
      if (op === "Ln" && f.length === 2 && !scale.b[0]) {
        const abs = typeof l === "object" && l[0] === "Abs" && l.length === 2;
        const g = polynomial(abs ? l[1] : l);
        if (g?.length !== 3 || (!abs && g[2][0] <= 0n)) return;
        if (sub(g[1], times(g[2], b))[0] || sub(g[0], times(g[2], c))[0])
          return;
        return multiply(multiply([scale.a], [b, [2n, 1n]]), M);
      }
    }
    function extract(f: Formula, sign: Rational): Formula {
      if (
        typeof f === "object" &&
        f.length === 3 &&
        (f[0] === "Add" || f[0] === "Subtract")
      )
        return [
          f[0],
          extract(f[1], sign),
          extract(f[2], f[0] === "Add" ? sign : neg(sign)),
        ];
      if (typeof f === "object" && f[0] === "Negate" && f.length === 2)
        return ["Negate", extract(f[1], neg(sign))];
      const part = cleared(f, coeff(sign));
      if (!part) return f;
      known = add(known, part);
      recognized.push({ term: f, cleared: part.map(format) });
      return 0;
    }
    const remaining = extract(candidate, one);
    const target = add(p, multiply([[-1n, 1n]], known));
    const verdict = checkLogs({ ...problem, p: target }, remaining);
    if (verdict.status !== "proven") return verdict;
    return {
      ...verdict,
      reason:
        "The quadratic has negative discriminant and is positive on the real line. Exact logarithmic and arctangent derivatives plus the remaining pole terms reconstruct the input numerator on every component.",
      artifact: {
        poleTerms: verdict.artifact,
        positiveQuadratic: q.map(format),
        fourACMinusBSquared: format(delta),
        recognized,
        originalNumerator: p.map(format),
      },
    };
  }
  return {
    value,
    assess,
    premises: polePremises(problem),
    method: "real partial fractions with an irreducible quadratic",
  };
}
