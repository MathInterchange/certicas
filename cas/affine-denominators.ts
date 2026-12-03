// An affine power over two affine factors, on the original real domain.
// The algebraic rewrite needs no assumption on the exponent. The finite
// binomial antiderivative additionally requires an integer exponent.
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import { latex, mathExpression } from "./mathjson.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

type Linear = { constant: Formula; slope: Formula };
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const neg = (a: Formula): Formula => ["Negate", a];
const pow = (a: Formula, b: Formula): Formula => ["Power", a, b];
const eq = (a: Formula, b: Formula): Formula => ["Equal", a, b];
const cases = (test: Formula, yes: Formula, no: Formula): Formula => [
  "Which",
  test,
  yes,
  "True",
  no,
];
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function node(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f.length === n + 1 && f[0] === h;
}
function branches(f: Formula, condition: Formula) {
  return node(f, "Which", 4) && f[3] === "True" && same(f[1], condition)
    ? ([f[2], f[4]] as const)
    : undefined;
}
function expression(l: Linear, t: Formula) {
  return add(l.constant, mul(l.slope, t));
}
function determinant(l: Linear, r: Linear) {
  return sub(mul(l.slope, r.constant), mul(r.slope, l.constant));
}
// On any pole-free real component z ≠ 0, logarithmic primitives may
// use log|z| or log(z^(2m))/(2m). For the latter, differentiation gives
// (2m) z^(2m-1)/((2m) z^(2m)) = 1/z, with a positive log argument.
function reciprocalLog(v: Formula, z: Formula) {
  if (node(v, "Ln", 1) && node(v[1], "Abs", 1)) return same(v[1][1], z);
  if (
    !node(v, "Divide", 2) ||
    !node(v[1], "Ln", 1) ||
    !node(v[1][1], "Power", 2)
  )
    return false;
  const [, base, n] = v[1][1];
  return (
    typeof n === "number" &&
    Number.isSafeInteger(n) &&
    n >= 2 &&
    n % 2 === 0 &&
    v[2] === n &&
    same(base, z)
  );
}
// The constant coefficient of a binomial expansion is 1 even when its
// center is zero. Spell it out to avoid relying on an engine's 0^0 convention.
const nonnegativePower = (x: Formula, n: Formula) =>
  cases(eq(n, 0), 1, pow(x, n));

export function affineDenominators(
  input: Formula,
  parameters: readonly string[],
) {
  let weight: Formula, denominator: Formula;
  if (node(input, "Divide", 2)) {
    weight = input[1];
    denominator = input[2];
  } else if (node(input, "Multiply", 2)) {
    const reciprocal = [input[1], input[2]].find(
      (f) => node(f, "Power", 2) && f[2] === -1 && node(f[1], "Multiply", 2),
    );
    if (!reciprocal || !node(reciprocal, "Power", 2)) return;
    denominator = reciprocal[1];
    weight = reciprocal === input[1] ? input[2] : input[1];
  } else return;
  if (!node(weight, "Power", 2) || !node(denominator, "Multiply", 2)) return;
  const base = weight[1],
    exponent = weight[2];
  if (
    !(typeof exponent === "number" && Number.isSafeInteger(exponent)) &&
    !(typeof exponent === "string" && parameters.includes(exponent))
  )
    return;
  const ring = new SparseRing(["x", ...parameters], "lex");
  function affine(f: Formula): Linear | undefined {
    const p = expand(ring, f);
    if (!p || p.terms.some(([e]) => e[0] > 1)) return;
    const constant = polynomialFormula(coefficientX(p, 0)),
      slope = polynomialFormula(coefficientX(p, 1));
    if (constant !== undefined && slope !== undefined)
      return { constant, slope };
  }
  const baseCoefficients = affine(base),
    left = affine(denominator[1]),
    right = affine(denominator[2]);
  if (!baseCoefficients || !left || !right) return;
  const { constant: e, slope: f } = baseCoefficients;
  const L = denominator[1],
    M = denominator[2],
    det = determinant(left, right);
  const premises = [
    {
      id: "nonzero-denominator",
      expression: {
        ...mathExpression(["NotEqual", denominator, 0]),
        latex: latex(denominator) + "\\ne 0",
      },
    },
  ];
  const used = premises.map((p) => p.id);
  const integerPremises = [...premises];
  if (typeof exponent !== "number" || exponent < 0) {
    const condition: Formula =
      typeof exponent === "number"
        ? ["NotEqual", base, 0]
        : ["Or", ["GreaterEqual", exponent, 0], ["NotEqual", base, 0]];
    const text =
      (typeof exponent === "number"
        ? ""
        : latex(exponent) + "\\geq 0\\;\\lor\\;") +
      latex(base) +
      "\\ne 0";
    integerPremises.push({
      id: "negative-power-domain",
      expression: { ...mathExpression(condition), latex: text },
    });
  }
  const open = (obligation: string, reason: string): Verdict => ({
    status: "unchecked",
    open: [obligation],
    reason,
  });
  let j = "j";
  while (parameters.includes(j)) j += "_";

  // The distinct-pole identity follows from b M - d L = det.
  // For det=0 and b,d nonzero, b M = d L gives a repeated pole.
  function rewrite(): Formula {
    const { constant: a, slope: b } = left!,
      { constant: c, slope: d } = right!;
    return cases(
      eq(b, 0),
      div(div(weight, M), a),
      cases(
        eq(d, 0),
        div(div(weight, L), c),
        cases(
          eq(det, 0),
          div(mul(b, weight), mul(d, pow(L, 2))),
          div(mul(weight, sub(div(b, L), div(d, M))), det),
        ),
      ),
    );
  }
  function assessRewrite(candidate: Formula): Verdict {
    const { constant: a, slope: b } = left!,
      { constant: c, slope: d } = right!;
    const first = branches(candidate, eq(b, 0)),
      second = first && branches(first[1], eq(d, 0)),
      pole = second && branches(second[1], eq(det, 0));
    const error = () =>
      open(
        "partial_fraction_identity",
        "The submitted split has an unverified pole or coefficient branch.",
      );
    if (
      !first ||
      !second ||
      !pole ||
      !same(first[0], div(div(weight, M), a)) ||
      !same(second[0], div(div(weight, L), c))
    )
      return error();
    const [repeat, distinct] = pole;
    if (
      !node(repeat, "Divide", 2) ||
      !node(repeat[1], "Multiply", 2) ||
      !same(repeat[1][2], weight) ||
      !node(repeat[2], "Multiply", 2) ||
      !same(repeat[2][2], pow(L, 2)) ||
      !node(distinct, "Divide", 2) ||
      !node(distinct[1], "Multiply", 2) ||
      !same(distinct[1][1], weight) ||
      !node(distinct[1][2], "Subtract", 2)
    )
      return error();
    const u = distinct[1][2][1],
      v = distinct[1][2][2];
    if (
      !node(u, "Divide", 2) ||
      !same(u[2], L) ||
      !node(v, "Divide", 2) ||
      !same(v[2], M) ||
      !same(distinct[2], det)
    )
      return error();
    const equalPolynomial = (x: Formula, y: Formula) => {
      const px = expand(ring, x),
        py = expand(ring, y);
      return px !== undefined && py !== undefined && px.equals(py);
    };
    if (
      !equalPolynomial(sub(mul(u[1], M), mul(v[1], L)), det) ||
      !same(repeat[2][1], d) ||
      !equalPolynomial(sub(mul(repeat[1][1], M), mul(d, L)), det)
    )
      return error();
    return {
      status: "proven",
      used,
      reason:
        "Clearing the two nonzero affine factors verifies the partial fractions. The vanishing determinant gives the repeated-pole formula, and constant factors have their own branches.",
      artifact: { determinant: det, carriedPower: weight },
    };
  }

  // For integer n>=0, expand t^n about the root r of a+bt. A term
  // (t-r)^(j-k) has a logarithmic primitive precisely when j=k-1.
  function polePrimitive(t: Formula, n: Formula, l: Linear, k: 1 | 2): Formula {
    const r = div(neg(l.constant), l.slope),
      z = sub(t, r),
      h = add(sub(j, k), 1);
    const term = cases(
      eq(j, k - 1),
      div(["Ln", pow(z, 2)], 2),
      div(pow(z, h), h),
    );
    const coefficient = mul(["Binomial", n, j], nonnegativePower(r, sub(n, j)));
    return div(
      ["Sum", mul(coefficient, term), ["Limits", j, 0, n]],
      pow(l.slope, k),
    );
  }
  function verifyPole(v: Formula, t: Formula, n: Formula, l: Linear, k: 1 | 2) {
    if (
      !node(v, "Divide", 2) ||
      !same(v[2], pow(l.slope, k)) ||
      !node(v[1], "Sum", 2)
    )
      return false;
    const [, summand, bounds] = v[1];
    if (
      !node(bounds, "Limits", 3) ||
      bounds[1] !== j ||
      bounds[2] !== 0 ||
      !same(bounds[3], n) ||
      !node(summand, "Multiply", 2) ||
      !node(summand[1], "Multiply", 2) ||
      !same(summand[1][1], ["Binomial", n, j])
    )
      return false;
    const centerPower = branches(summand[1][2], eq(sub(n, j), 0));
    if (
      !centerPower ||
      centerPower[0] !== 1 ||
      !node(centerPower[1], "Power", 2) ||
      !same(centerPower[1][2], sub(n, j))
    )
      return false;
    // The root is read from the submitted coefficient. Its denominator must
    // be the known nonzero slope; verify its numerator in the coefficient ring.
    const r = centerPower[1][1];
    if (!node(r, "Divide", 2) || !same(r[2], l.slope)) return false;
    const residual = expand(ring, add(r[1], l.constant));
    if (
      !residual ||
      residual.terms.length ||
      JSON.stringify(r[1]).includes('"x"')
    )
      return false;
    const z = sub(t, r),
      primitive = branches(summand[2], eq(j, k - 1));
    if (
      !primitive ||
      !reciprocalLog(primitive[0], z) ||
      !node(primitive[1], "Divide", 2)
    )
      return false;
    const h = add(sub(j, k), 1);
    return same(primitive[1][2], h) && same(primitive[1][1], pow(z, h));
  }

  // For a noninteger exponent s=p+1 is never an integer. In the first
  // chart z=−B t/A; in the second chart y=1/z. The original pole at z=1
  // disconnects the charts, so no finite value or gluing constant is needed
  // there. Both Gauss arguments lie on the real analytic branch below one.
  function gaussPole(t: Formula, p: Formula, pole: Linear, order: 1 | 2) {
    const { constant: A, slope: B } = pole;
    const s = add(p, 1),
      d = sub(s, order),
      z = div(neg(mul(B, t)), A);
    const original = pow(t, p);
    const outside = order === 1 ? original : div(original, t);
    const exteriorMoment = div(outside, mul(pow(B, order), d));
    function gauss(a: Formula, u: Formula): Formula {
      return ["Hypergeometric2F1", order, a, add(a, 1), u];
    }
    const exterior = mul(exteriorMoment, gauss(neg(d), div(1, z)));
    const interior = mul(
      div(mul(t, original), mul(pow(A, order), s)),
      gauss(s, z),
    );
    return cases(
      eq(A, 0),
      exteriorMoment,
      cases(["GreaterEqual", ["Re", z], 1], exterior, interior),
    );
  }
  function verifyGaussPole(
    v: Formula,
    t: Formula,
    p: Formula,
    pole: Linear,
    order: 1 | 2,
  ) {
    const { constant: A, slope: B } = pole,
      s = add(p, 1),
      d = sub(s, order),
      z = div(neg(mul(B, t)), A);
    const origin = branches(v, eq(A, 0)),
      charts = origin && branches(origin[1], ["GreaterEqual", ["Re", z], 1]);
    if (!origin || !charts || !node(origin[0], "Divide", 2)) return false;
    const original = pow(t, p),
      expectedOutside = order === 1 ? original : div(original, t);
    if (
      !same(origin[0][1], expectedOutside) ||
      !same(origin[0][2], mul(pow(B, order), d))
    )
      return false;
    function moment(
      v: Formula,
      coefficient: Formula,
      index: Formula,
      argument: Formula,
    ) {
      if (
        !node(v, "Multiply", 2) ||
        !same(v[1], coefficient) ||
        !node(v[2], "Hypergeometric2F1", 4)
      )
        return false;
      const [, a, b, c, u] = v[2];
      return (
        ((same(a, order) && same(b, index)) ||
          (same(a, index) && same(b, order))) &&
        same(c, add(index, 1)) &&
        same(u, argument)
      );
    }
    return (
      moment(charts[0], origin[0], neg(d), div(1, z)) &&
      moment(charts[1], div(mul(t, original), mul(pow(A, order), s)), s, z)
    );
  }

  function rationalPrimitive(
    t: Formula,
    n: Formula,
    l: Linear,
    r: Linear,
    fractional = false,
  ): Formula {
    const { constant: a, slope: b } = l,
      { constant: c, slope: d } = r,
      delta = determinant(l, r);
    const q = add(n, 1);
    const constant = div(
      fractional ? mul(t, pow(t, n)) : pow(t, q),
      mul(q, mul(a, c)),
    );
    const pole = fractional ? gaussPole : polePrimitive;
    const J = pole(t, n, l, 1),
      K = pole(t, n, r, 1);
    return cases(
      eq(b, 0),
      cases(eq(d, 0), constant, div(K, a)),
      cases(
        eq(d, 0),
        div(J, c),
        cases(
          eq(delta, 0),
          div(mul(b, pole(t, n, l, 2)), d),
          div(sub(mul(b, J), mul(d, K)), delta),
        ),
      ),
    );
  }
  function verifyRational(
    v: Formula,
    t: Formula,
    n: Formula,
    l: Linear,
    r: Linear,
    fractional = false,
  ) {
    const { constant: a, slope: b } = l,
      { constant: c, slope: d } = r,
      delta = determinant(l, r),
      q = add(n, 1);
    const pole = fractional ? verifyGaussPole : verifyPole;
    const leftZero = branches(v, eq(b, 0)),
      both = leftZero && branches(leftZero[0], eq(d, 0)),
      rightZero = leftZero && branches(leftZero[1], eq(d, 0)),
      poles = rightZero && branches(rightZero[1], eq(delta, 0));
    if (
      !both ||
      !rightZero ||
      !poles ||
      !same(
        both[0],
        div(fractional ? mul(t, pow(t, n)) : pow(t, q), mul(q, mul(a, c))),
      )
    )
      return false;
    const [, onlyRight] = both,
      [onlyLeft] = rightZero,
      [repeated, distinct] = poles;
    if (
      !node(onlyRight, "Divide", 2) ||
      !same(onlyRight[2], a) ||
      !pole(onlyRight[1], t, n, r, 1) ||
      !node(onlyLeft, "Divide", 2) ||
      !same(onlyLeft[2], c) ||
      !pole(onlyLeft[1], t, n, l, 1)
    )
      return false;
    if (
      !node(repeated, "Divide", 2) ||
      !same(repeated[2], d) ||
      !node(repeated[1], "Multiply", 2) ||
      !same(repeated[1][1], b) ||
      !pole(repeated[1][2], t, n, l, 2)
    )
      return false;
    if (
      !node(distinct, "Divide", 2) ||
      !same(distinct[2], delta) ||
      !node(distinct[1], "Subtract", 2)
    )
      return false;
    const [, u, w] = distinct[1];
    if (
      !node(u, "Multiply", 2) ||
      !same(u[1], b) ||
      !pole(u[2], t, n, l, 1) ||
      !node(w, "Multiply", 2) ||
      !same(w[1], d) ||
      !pole(w[2], t, n, r, 1)
    )
      return false;
    // Recheck B(C+Dt)-D(A+Bt)=delta as a coefficient identity, valid
    // also on the repeated-root branch after setting delta to zero.
    const p = expand(
      ring,
      sub(sub(mul(b, expression(r, "x")), mul(d, expression(l, "x"))), delta),
    );
    return !!p && !p.terms.length;
  }

  function substituted(l: Linear, inverted: boolean): Linear {
    const shift = sub(mul(f, l.constant), mul(l.slope, e));
    return inverted
      ? { constant: l.slope, slope: shift }
      : { constant: shift, slope: l.slope };
  }
  function value(): Formula {
    const positive = rationalPrimitive(
      base,
      exponent,
      substituted(left!, false),
      substituted(right!, false),
    );
    const inverse = rationalPrimitive(
      div(1, base),
      neg(exponent),
      substituted(left!, true),
      substituted(right!, true),
    );
    return cases(
      eq(f, 0),
      mul(pow(e, exponent), rationalPrimitive("x", 0, left!, right!)),
      cases(
        ["GreaterEqual", exponent, 0],
        mul(f, positive),
        mul(neg(f), inverse),
      ),
    );
  }
  function nonintegerValue(): Formula {
    return cases(
      eq(f, 0),
      mul(pow(e, exponent), rationalPrimitive("x", 0, left!, right!)),
      mul(
        f,
        rationalPrimitive(
          base,
          exponent,
          substituted(left!, false),
          substituted(right!, false),
          true,
        ),
      ),
    );
  }
  function assessSplit(integerValue: Formula, noninteger: Formula): Verdict {
    if (typeof exponent !== "string") return assess(integerValue);
    const integral = assess(integerValue, [exponent]);
    const split = branches(noninteger, eq(f, 0));
    if (
      integral.status !== "proven" ||
      !split ||
      !node(split[0], "Multiply", 2) ||
      !same(split[0][1], pow(e, exponent)) ||
      !verifyRational(split[0][2], "x", 0, left!, right!) ||
      !node(split[1], "Multiply", 2) ||
      !same(split[1][1], f) ||
      !verifyRational(
        split[1][2],
        base,
        exponent,
        substituted(left!, false),
        substituted(right!, false),
        true,
      )
    )
      return open(
        "affine_power_pole_cases",
        "The submitted integer branch, affine substitution or noninteger pole moment is unverified.",
      );
    return {
      status: "proven",
      used: integerPremises.map((p) => p.id),
      reason:
        "For integer powers the finite binomial pole expansions differentiate term by term. Otherwise each reduced pole of order k=1 or 2 uses the Gauss moment G(u) satisfying uG′+aG=a(1−u)^(-k). Its Taylor coefficients prove the identity near zero and analytic continuation extends it on the entire real interval u<1. The source pole separates the direct chart from its reciprocal. A pole centered at the power base integrates as a monomial. The original power t^p is retained; at an admitted t=0 with p>0 its primitive prefactor t·t^p has derivative zero. The constant slope and repeated-pole identities are checked separately.",
      artifact: {
        base,
        exponent,
        integer: integral.artifact,
        orders: [1, 2],
        gaussSeries: "(k)_j a / ((a+j) j!)",
        charts: ["z=−Bt/A below 1", "1/z below 1 for z>1"],
        noninteger: "p+1 and p+1−k cannot vanish for noninteger p",
      },
    };
  }
  function assess(
    candidate: Formula,
    integerParameters: readonly string[] = [],
  ): Verdict {
    if (
      typeof exponent !== "number" &&
      !integerParameters.includes(exponent as string)
    )
      return open(
        "integer_exponent_or_real_power_primitive",
        "The finite binomial expansion requires an integer exponent. The general real-exponent primitive remains open.",
      );
    const slope = branches(candidate, eq(f, 0)),
      sign = slope && branches(slope[1], ["GreaterEqual", exponent, 0]);
    const unverified = () =>
      open(
        "rational_power_derivative",
        "The candidate is missing a verified slope, integer-power, finite-sum or pole branch.",
      );
    if (
      !slope ||
      !sign ||
      !node(slope[0], "Multiply", 2) ||
      !same(slope[0][1], pow(e, exponent)) ||
      !verifyRational(slope[0][2], "x", 0, left!, right!)
    )
      return unverified();
    const [p, m] = sign;
    if (
      !node(p, "Multiply", 2) ||
      !same(p[1], f) ||
      !verifyRational(
        p[2],
        base,
        exponent,
        substituted(left!, false),
        substituted(right!, false),
      ) ||
      !node(m, "Multiply", 2) ||
      !same(m[1], neg(f)) ||
      !verifyRational(
        m[2],
        div(1, base),
        neg(exponent),
        substituted(left!, true),
        substituted(right!, true),
      )
    )
      return unverified();
    return {
      status: "proven",
      used: integerPremises.map((p) => p.id),
      reason:
        "The integer-exponent branches reduce to a finite binomial expansion at each affine pole. Termwise differentiation recovers the expansion, including the logarithmic term. The reciprocal substitution is used only for a negative exponent, where the original power already excludes zero.",
      artifact: {
        exponent,
        determinant: det,
        boundIndex: j,
        substitutions: [base, div(1, base)],
        constants:
          "independent on each connected component of the original domain",
      },
    };
  }
  return {
    base,
    exponent,
    denominator,
    premises,
    integerPremises,
    value,
    assess,
    nonintegerValue,
    assessSplit,
    rewrite,
    assessRewrite,
    method: "finite binomial expansion at affine poles",
  };
}
