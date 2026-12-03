// y y'' − (y')² = P(x)y² on a connected real interval. On a nonzero
// component (y'/y)'=P; its exponential solution cannot meet zero.
import { realOdeRequest, secondOrderPolynomial } from "./real-ode-request.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  differentiateX as D,
  coefficientX,
  polynomialFormula,
  expand,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import {
  rational,
  times,
  plus,
  format,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const coeff = (p: SparsePolynomial, e: number[]) =>
  p.terms.find(([j]) => same(j, e))?.[1] ?? zero;
const node = (
  v: unknown,
  k: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === k && v.length === n + 1;
export function logDerivativeOde(source: Record<string, unknown>) {
  const request = realOdeRequest(source);
  if (!request) return;
  const op = secondOrderPolynomial(request);
  if (!op) return;
  const A = coeff(op, [0, 1, 0, 1]),
    B = coeff(op, [0, 0, 2, 0]);
  if (!A[0] || plus(A, B)[0] !== 0n) return;
  const rest = op.terms.filter(
    ([e]) => !same(e, [0, 1, 0, 1]) && !same(e, [0, 0, 2, 0]),
  );
  if (
    rest.some(([[j, y, dy, ddy]]) => j > 62 || y !== 2 || dy !== 0 || ddy !== 0)
  )
    return;
  const { x } = request;
  const K = new SparseRing([x, "C1", "C2"], "lex");
  const P = K.fromTerms(
    rest.map(([[j], q]) => [
      [j, 0, 0],
      format(times(q, rational(-A[1], A[0]))),
    ]),
  );
  const phase = K.fromTerms(
    P.terms.map(([[j], q]) => [
      [j + 2, 0, 0],
      format(times(q, rational(1n, BigInt((j + 1) * (j + 2))))),
    ]),
  ).add(K.generator(x).mul(K.generator("C2")));
  const exponent = polynomialFormula(phase);
  if (exponent === undefined) return;
  const value: Formula = ["Multiply", "C1", ["Exp", exponent]];
  function analyze(v: unknown) {
    if (v === 0)
      return {
        amplitude: K.constant(0),
        phase: K.constant(0),
        residual: K.constant(0),
      };
    const term = translate(v);
    if (!node(term, "Multiply", 2)) return;
    const [a, e] = node(term[1], "Exp", 1)
      ? [term[2], term[1]]
      : [term[1], term[2]];
    if (!node(e, "Exp", 1)) return;
    const amplitude = expand(K, a),
      phase = expand(K, e[1]);
    if (!amplitude || !phase || amplitude.terms.some(([[j]]) => j !== 0))
      return;
    return { amplitude, phase, residual: D(D(phase)).sub(P) };
  }
  function assess(v: unknown): Verdict {
    const t = analyze(v);
    if (!t)
      return {
        status: "unchecked",
        reason:
          "A polynomial phase and an x-independent amplitude remain to be established.",
        open: ["real_exponential_family"],
      };
    if (t.amplitude.terms.length && t.residual.terms.length)
      return {
        status: "unchecked",
        reason:
          "The second derivative of the submitted phase differs from the forcing.",
        open: ["differential_residual"],
      };
    const slope = coefficientX(D(t.phase), 0),
      offset = coefficientX(t.phase, 0);
    const affine = [slope, t.amplitude].every((p) =>
      p.terms.every(([[, i, j]]) => i + j <= 1),
    );
    const ad = times(coeff(t.amplitude, [0, 1, 0]), coeff(slope, [0, 0, 1])),
      bc = times(coeff(t.amplitude, [0, 0, 1]), coeff(slope, [0, 1, 0]));
    const determinant = plus(ad, [-bc[0], bc[1]]);
    const artifact = {
      forcing: P.toJSON().terms,
      domain: "real line",
      residual: 0,
      amplitudeSlopeDeterminant: format(determinant),
      equationAdmitsZero: true,
    };
    if (
      !affine ||
      !determinant[0] ||
      offset.terms.some(([[, i, j]]) => i + j !== 0)
    )
      return {
        status: "unchecked",
        open: ["complete_solution_family"],
        reason:
          "The expression satisfies the equation. Independent coverage of all real amplitudes and logarithmic slopes remains open.",
        artifact,
      };
    return {
      status: "proven",
      reason:
        "The phase has second derivative P and the constants span every amplitude and slope. On a nonzero component (y′/y)′=P, so each solution has this exponential form. A finite endpoint has a nonzero limit, ruling out a junction with zero. The zero solution is attained by zero amplitude.",
      artifact,
    };
  }
  function post(v: unknown): Formula[] | undefined {
    const t = analyze(v);
    if (!t) return;
    if (!t.amplitude.terms.length || !t.residual.terms.length) return [0];
    const X = new SparseRing([x], "lex");
    const atOne = (p: SparsePolynomial) =>
      polynomialFormula(
        X.fromTerms(p.terms.map(([[j], q]) => [[j], format(q)])),
      );
    const a = atOne(t.amplitude),
      s = atOne(t.phase),
      r = atOne(t.residual.scale(A));
    if (a !== undefined && s !== undefined && r !== undefined)
      return [["Multiply", ["Power", a, 2], ["Exp", ["Multiply", 2, s]], r]];
  }
  return { value, assess, post };
}
