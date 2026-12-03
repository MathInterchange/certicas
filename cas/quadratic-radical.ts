// Polynomial multiples of a real half-integer power of a quadratic.
// Reduce N/sqrt(Q) d x to d(T sqrt(Q)) plus one Euler moment.
import type { Formula } from "./logarithmic.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  coefficientX,
  differentiateAxis,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { pushCoordinate } from "./trig-substitution.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const op = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : op("Add", a, b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : op("Multiply", a, b);
const div = (a: Formula, b: Formula): Formula =>
  a === 0 ? 0 : b === 1 ? a : op("Divide", a, b);
const neg = (a: Formula): Formula => ["Negate", a];
const root = (a: Formula): Formula => ["Sqrt", a];
const logAbs = (a: Formula) => div(["Ln", op("Power", a, 2)], 2);
function when(h: string, a: Formula, yes: Formula, no: Formula): Formula {
  if (typeof a === "number")
    return (h === "Equal" ? a === 0 : a > 0) ? yes : no;
  return ["Which", op(h, a, 0), yes, "True", no];
}
function factors(f: Formula): Formula[] {
  return typeof f === "object" && f[0] === "Multiply" && f.length === 3
    ? [...factors(f[1]), ...factors(f[2])]
    : [f];
}
export function realHalfPower(
  f: Formula,
): { Q: Formula; twice: number; strict: boolean } | undefined {
  if (typeof f !== "object") return;
  if (f[0] === "Sqrt" && f.length === 2)
    return { Q: f[1], twice: 1, strict: false };
  if (f[0] !== "Power" || f.length !== 3) return;
  if (f[2] === -1) {
    const inner = realHalfPower(f[1]);
    return inner && { ...inner, twice: -inner.twice, strict: true };
  }
  const p = f[2];
  if (
    typeof p === "object" &&
    p.length === 3 &&
    p[0] === "Divide" &&
    p[2] === 2 &&
    typeof p[1] === "number" &&
    Number.isInteger(p[1]) &&
    p[1] % 2 !== 0
  )
    return { Q: f[1], twice: p[1], strict: p[1] < 0 };
}
// Clear each leading coefficient in the parameter ring before descending.
// Every proposed reduction is checked by differentiating its two terms back.
function reduceMoment(
  Q: SparsePolynomial,
  N: SparsePolynomial,
  dimension: 1 | 2,
) {
  const ring = Q.ring,
    X = ring.generator("x"),
    dQ = differentiateAxis(Q, 0),
    a = coefficientX(Q, dimension);
  let R = N,
    T = ring.constant(0),
    den = ring.constant(1);
  while (R.terms.length && R.terms[0][0][0] >= dimension - 1) {
    const d = R.terms[0][0][0],
      k = d + 1 - dimension,
      coefficient = coefficientX(R, d);
    const change = X.pow(k).mul(coefficient);
    const scale = a.scale([BigInt(2 * k + dimension), 2n]);
    R = R.mul(scale).sub(
      differentiateAxis(X.pow(k), 0)
        .mul(Q)
        .add(X.pow(k).mul(dQ).scale([1n, 2n]))
        .mul(coefficient),
    );
    T = T.mul(scale).add(change);
    den = den.mul(scale);
  }
  const residual = differentiateAxis(T, 0)
    .mul(Q)
    .add(T.mul(dQ).scale([1n, 2n]))
    .add(R);
  if (!residual.equals(N.mul(den))) return;
  const [t, c, d] = [T, R, den].map((p) => polynomialFormula(p));
  if (t === undefined || c === undefined || d === undefined) return;
  return { t, c, d };
}
export function quadraticRadical(
  input: Formula,
  parameters: readonly string[],
) {
  const fs =
    typeof input === "object" && input.length === 3 && input[0] === "Divide"
      ? [...factors(input[1]), op("Power", input[2], -1)]
      : factors(input);
  const i = fs.findIndex((v) => realHalfPower(v) !== undefined);
  if (i < 0) return;
  const { Q: arg, twice, strict } = realHalfPower(fs[i])!;
  if (twice < -1 || twice > 9) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    X = ring.generator("x");
  const Q = expand(ring, arg),
    P = expand(ring, fs.filter((_, k) => k !== i).reduce(mul, 1 as Formula));
  if (!Q || !P || Q.terms[0]?.[0][0] !== 2 || (P.terms[0]?.[0][0] ?? 0) > 8)
    return;
  const A = coefficientX(Q, 2),
    B = coefficientX(Q, 1),
    C = coefficientX(Q, 0),
    linear = B.mul(X).add(C);
  const [a, b, disc, z, flatP] = [
    A,
    B,
    B.pow(2).sub(A.mul(C).scale([4n, 1n])),
    differentiateAxis(Q, 0),
    P,
  ].map((p, i) => polynomialFormula(p, i === 4));
  if (
    a === undefined ||
    b === undefined ||
    disc === undefined ||
    z === undefined ||
    flatP === undefined
  )
    return;
  const l = (twice + 1) / 2,
    regular = reduceMoment(Q, P.mul(Q.pow(l)), 2);
  if (!regular) return;
  const w = root(arg),
    flat = mul(flatP, fs[i]);
  let degenerate = flat;
  if (B.terms.length) {
    const line = reduceMoment(linear, P.mul(linear.pow(l)), 1);
    if (!line) return;
    degenerate = when("Equal", b, flat, div(mul(line.t, w), line.d));
  }
  const posRoot = root(a),
    twoRoot = mul(2, posRoot);
  const euler = div(logAbs(add(z, mul(twoRoot, w))), posRoot);
  const arc = div(neg(["Arcsin", div(z, root(disc))]), root(neg(a)));
  const primitive = (J: Formula) =>
    div(add(mul(regular.t, w), mul(regular.c, J)), regular.d);
  let repeated: Formula;
  if (twice < 0)
    // At a double root Q'² = 4aQ. The strict source domain excludes Q'=0.
    repeated = primitive(div(mul(mul(2, w), logAbs(z)), z));
  else {
    // At a double zero, match the constants of both signed polynomial
    // primitives at the vertex before multiplying by sign(Q′).
    const T = polynomialFormula(
      P.mul(Q.pow((twice - 1) / 2)).mul(differentiateAxis(Q, 0)),
      true,
    );
    if (T === undefined) return;
    const vertex = div(neg(b), mul(2, a));
    repeated = div(
      mul(
        when("Greater", z, 1, -1),
        op("Subtract", T, pushCoordinate(T, vertex)),
      ),
      twoRoot,
    );
  }
  const negative = when("Greater", disc, primitive(arc), 0);
  const withDoubleRoot = (branch: Formula) =>
    when(
      "Equal",
      a,
      degenerate,
      when(
        "Greater",
        a,
        when("Equal", disc, branch, primitive(euler)),
        negative,
      ),
    );
  const value = withDoubleRoot(repeated);
  const premises = [
    {
      id: "quadratic-radical-domain",
      expression: mathExpression(
        op(strict ? "Greater" : "GreaterEqual", arg, 0),
      ),
    },
  ];
  const expected = JSON.stringify(value);
  const signedDouble =
    twice < 0
      ? JSON.stringify(
          withDoubleRoot(
            primitive(div(mul(when("Greater", z, 1, -1), logAbs(z)), posRoot)),
          ),
        )
      : undefined;
  function assess(v: Formula): Verdict {
    const submitted = JSON.stringify(v);
    if (submitted !== expected && submitted !== signedDouble)
      return {
        status: "unchecked",
        open: ["quadratic_radical_derivative"],
        reason:
          "The submitted Euler moment or one of its real branches differs.",
      };
    return {
      status: "proven",
      used: ["quadratic-radical-domain"],
      reason:
        "Polynomial reduction checks N = Q T′ + Q′ T/2 + c after clearing coefficients. The Euler substitution Q′+2√a√Q gives the remaining logarithm for a positive leading coefficient; completing the square gives an arcsine for a negative one. At an admitted simple endpoint the primitive extends continuously with the one-sided derivative of the integral. The double-root branch matches the signed polynomial primitives at the vertex. Linear and constant specializations are checked separately.",
      artifact: {
        radicand: arg,
        twicePower: twice,
        discriminant: disc,
        reduction: regular,
      },
    };
  }
  return {
    method: "real quadratic radical reduction and Euler substitution",
    principalEuler: {
      leading: a,
      discriminant: disc,
      logArgument: op("Power", add(z, mul(twoRoot, w)), 2),
    },
    value: (): Formula => JSON.parse(expected),
    premises,
    assess,
  };
}
