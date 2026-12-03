// Polynomial moments of an affine inverse circular or hyperbolic function.
import { type Formula } from "./logarithmic.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import {
  coefficientX,
  differentiateAxis,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparsePolynomial, SparseRing } from "./sparse.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const heads = ["Arcsin", "Arccos", "Arcsinh", "Arccosh"];
const slots = ["inverseZ", "inverseU", "inverseW"];
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function findInverse(f: Formula): readonly [string, ...Formula[]] | undefined {
  if (typeof f !== "object") return;
  if (f.length === 2 && heads.includes(f[0])) return f;
  for (const a of f.slice(1)) {
    const v = findInverse(a);
    if (v) return v;
  }
}
function substitute(
  f: Formula,
  rule: (v: Formula) => Formula | undefined,
): Formula {
  const result = rule(f);
  return result !== undefined
    ? result
    : typeof f !== "object"
      ? f
      : [f[0], ...f.slice(1).map((a) => substitute(a, rule))];
}
const divide = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Divide", a, b];
export function inverseMoments(input: Formula, parameters: readonly string[]) {
  const inv = findInverse(input);
  if (!inv || parameters.some((p) => slots.includes(p))) return;
  const [head, arg] = inv,
    ring = new SparseRing(["x", ...slots, ...parameters], "lex"),
    [x, z, u, w] = ring.variables.slice(0, 4).map((s) => ring.generator(s)),
    zero = ring.constant(0),
    one = ring.constant(1);
  // Reject user symbols equal to the internal generators even if undeclared.
  function free(f: Formula): boolean {
    return typeof f === "string"
      ? f === "x" || parameters.includes(f)
      : typeof f === "number" || f.slice(1).every(free);
  }
  if (!free(input)) return;
  const affine = expand(ring, arg);
  if (!affine || affine.terms.some(([e]) => e[0] > 1)) return;
  const offset = coefficientX(affine, 0),
    b = coefficientX(affine, 1);
  if (!b.terms.length) return;
  const slope = polynomialFormula(b);
  if (slope === undefined) return;
  const circular = head === "Arcsin" || head === "Arccos";
  const sign = head === "Arccos" ? -1 : 1,
    q0 = head === "Arccosh" ? -1 : 1,
    q2 = circular ? -1 : 1;
  const scale = (p: SparsePolynomial, n: number, d = 1) =>
    p.scale(rational(BigInt(n), BigInt(d)));
  const radicand = (v: SparsePolynomial) =>
    ring.constant(q0).add(scale(v.pow(2), q2));
  const sq: Formula = ["Power", arg, 2],
    rad: Formula =
      head === "Arccosh"
        ? ["Subtract", sq, 1]
        : circular
          ? ["Subtract", 1, sq]
          : ["Add", 1, sq];
  const root: Formula = ["Sqrt", rad];
  let reciprocal = false,
    source = input;
  if (
    typeof input === "object" &&
    input[0] === "Divide" &&
    typeof input[2] === "object" &&
    input[2][0] === "Sqrt" &&
    input[2].length === 2
  ) {
    const den = expand(ring, input[2][1]);
    if (!den?.equals(radicand(affine))) return;
    reciprocal = true;
    source = input[1];
  }
  const p = expand(
    ring,
    substitute(source, (v) => (same(v, inv) ? slots[1] : undefined)),
  );
  if (
    !p ||
    !p.terms.some(([e]) => e[2] > 0) ||
    p.terms.some(([e]) => e[0] + e[2] > 14)
  )
    return;
  const degree = p.terms[0][0][0];
  // b^degree P((z-offset)/b,u), without introducing any generic slope assumption.
  let transformed = zero;
  for (const [e, k] of p.terms) {
    const coeff = new SparsePolynomial(ring, [
      [e.map((v, i) => (i === 0 ? 0 : v)), k],
    ]);
    transformed = transformed.add(
      coeff.mul(z.sub(offset).pow(e[0])).mul(b.pow(degree - e[0])),
    );
  }
  const cache = new Map<string, SparsePolynomial>();
  function moment(i: number, j: number, overRoot: boolean): SparsePolynomial {
    const key = [i, j, overRoot].join(","),
      known = cache.get(key);
    if (known) return known;
    let v: SparsePolynomial;
    if (!overRoot) {
      v = z.pow(i + 1).mul(u.pow(j));
      if (j) v = v.sub(scale(moment(i + 1, j - 1, true), sign * j));
      v = scale(v, 1, i + 1);
    } else if (!i) v = scale(u.pow(j + 1), sign, j + 1);
    else {
      v = z
        .pow(i - 1)
        .mul(w)
        .mul(u.pow(j));
      if (i > 1) v = v.sub(scale(moment(i - 2, j, true), (i - 1) * q0));
      if (j) v = v.sub(scale(moment(i - 1, j - 1, false), sign * j));
      v = scale(v, 1, i * q2);
    }
    cache.set(key, v);
    return v;
  }
  let primitive = zero;
  for (const [e, k] of transformed.terms) {
    const coeff = new SparsePolynomial(ring, [
      [e.map((v, i) => (i === 1 || i === 2 ? 0 : v)), k],
    ]);
    primitive = primitive.add(coeff.mul(moment(e[1], e[2], reciprocal)));
  }
  const scaleFactor = polynomialFormula(b.pow(degree + 1)),
    body = polynomialFormula(primitive),
    flat = polynomialFormula(p, true);
  if (body === undefined || flat === undefined || scaleFactor === undefined)
    return;
  const render = (f: Formula) =>
    substitute(f, (v) =>
      v === slots[0]
        ? arg
        : v === slots[1]
          ? inv
          : v === slots[2]
            ? root
            : undefined,
    );
  const moving = divide(render(body), scaleFactor),
    stationary = divide(render(flat), reciprocal ? root : 1);
  const value: Formula =
    typeof slope === "number"
      ? moving
      : ["Which", ["Equal", slope, 0], stationary, "True", moving];
  const guard: Formula | undefined = circular
    ? [reciprocal ? "Less" : "LessEqual", ["Abs", arg], 1]
    : head === "Arccosh"
      ? [reciprocal ? "Greater" : "GreaterEqual", arg, 1]
      : undefined;
  const premises = guard
    ? [{ id: "inverse-real-domain", expression: mathExpression(guard) }]
    : [];
  function assess(candidate: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason: "The inverse-function moment or its real branch is unresolved.",
      open: ["inverse_moment_derivative"],
    };
    if (!same(candidate, value)) return open;
    // w u'=sign and w w'=q2 z. Check the derivative in Q[z,u,w]/(w²-q(z)).
    const derivative = differentiateAxis(primitive, 1)
      .mul(w)
      .add(scale(differentiateAxis(primitive, 2), sign))
      .add(scale(differentiateAxis(primitive, 3).mul(z), q2));
    const quotient = derivative
      .sub(reciprocal ? transformed : transformed.mul(w))
      .quotient(w.pow(2).sub(radicand(z)));
    if (!quotient) return open;
    return {
      status: "proven",
      used: premises.map((v) => v.id),
      reason:
        "The chain rule and the quadratic radical identity recover every source coefficient. At an admitted endpoint continuity of the integrand and primitive gives the one-sided derivative by the mean value theorem. At zero slope the inverse value is constant and polynomial integration applies.",
      artifact: {
        argument: arg,
        radicand: rad,
        derivativeQuotient: quotient.toJSON(),
        weightDegree: degree,
        reciprocalRoot: reciprocal,
      },
    };
  }
  return {
    method: "integration by parts for inverse-function moments",
    value: () => value,
    premises,
    assess,
  };
}
