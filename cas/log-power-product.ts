// For U=a+b log(c x^n) and V=x(gx)^m the primitive V F(U) must
// satisfy h F' + r F = U^p, where h=bn and r=m+1.
import { monomialDilation } from "./monomial-dilation.ts";
import type { Formula } from "./logarithmic.ts";
import { mathExpression, realContext } from "./mathjson.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";
const node = (
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const pow = (a: Formula, b: Formula): Formula => ["Power", a, b];
const neg = (a: Formula): Formula => ["Negate", a];
const fact = (a: Formula): Formula => ["Factorial", a];
const zero = (a: Formula): Formula => ["Equal", a, 0];
const split = (g: Formula, a: Formula, b: Formula): Formula => [
  "Which",
  g,
  a,
  "True",
  b,
];
const parts = (f: Formula, g: Formula) =>
  node(f, "Which", 4) && same(f[1], g) && f[3] === "True"
    ? { yes: f[2], no: f[4] }
    : undefined;
function other(f: Formula, head: string, a: Formula) {
  if (!node(f, head, 2)) return;
  if (same(f[1], a)) return f[2];
  if (same(f[2], a)) return f[1];
}
export function logPowerProduct(input: Formula, parameters: readonly string[]) {
  const scalar = (f: Formula) =>
    Number.isSafeInteger(f) ||
    (typeof f === "string" && parameters.includes(f) && f !== "x");
  function monomial(
    f: Formula,
  ): { weight: Formula; degree: Formula; scale: Formula } | undefined {
    if (f === 1) return { weight: 1, degree: 0, scale: 1 };
    if (f === "x") return { weight: f, degree: 1, scale: 1 };
    if (!node(f, "Power", 2)) return;
    const exponent = f[2];
    if (!(
      scalar(exponent) ||
      (node(exponent, "Add", 2) && exponent.slice(1).every(scalar))
    ))
      return;
    if (f[1] === "x") return { weight: f, degree: exponent, scale: 1 };
    if (!node(f[1], "Multiply", 2)) return;
    const scale = f[1].slice(1).find(scalar);
    if (scale === undefined) return;
    const t = other(f[1], "Multiply", scale);
    if (t === "x") return { weight: f, degree: exponent, scale };
    if (t && node(t, "Power", 2) && t[1] === "x" && scalar(t[2]))
      return { weight: f, degree: mul(t[2], exponent), scale };
  }
  let factor: Formula = input;
  let m = monomial(1)!;
  if (node(input, "Multiply", 2)) {
    const left = monomial(input[1]);
    const right = monomial(input[2]);
    if (!left && !right) return;
    m = (left ?? right)!;
    factor = left ? input[2] : input[1];
  } else if (node(input, "Divide", 2)) {
    const numerator = monomial(input[1]),
      denominator = monomial(input[2]);
    if (numerator) {
      m = numerator;
      factor = pow(input[2], -1);
    } else if (denominator) {
      m = {
        weight: div(1, denominator.weight),
        degree: neg(denominator.degree),
        scale: denominator.scale,
      };
      factor = input[1];
    } else return;
  }
  const { weight, degree, scale: g } = m;
  const outer = node(factor, "Sqrt", 1) ? pow(factor[1], div(1, 2)) : factor;
  if (!node(outer, "Power", 2)) return;
  const U = outer[1],
    p = outer[2];
  if (
    !scalar(p) &&
    !(
      node(p, "Divide", 2) &&
      Number.isSafeInteger(p[1]) &&
      Number.isSafeInteger(p[2]) &&
      p[2] !== 0
    )
  )
    return;
  let b: Formula = 1,
    log = U;
  if (node(U, "Add", 2)) {
    const a = U.slice(1).find(scalar);
    if (a === undefined) return;
    const bLog = other(U, "Add", a);
    if (!bLog || !node(bLog, "Multiply", 2)) return;
    const scale = bLog.slice(1).find(scalar);
    if (scale === undefined) return;
    b = scale;
    log = other(bLog, "Multiply", b)!;
  }
  if (!log || !node(log, "Ln", 1) || !node(log[1], "Multiply", 2)) return;
  const argument = log[1],
    c = argument.slice(1).find(scalar);
  if (c === undefined) return;
  const xn = other(argument, "Multiply", c);
  if (!xn || !node(xn, "Power", 2) || xn[1] !== "x" || !scalar(xn[2])) return;
  const h = mul(b, xn[2]),
    r = add(degree, 1),
    V = mul("x", weight),
    k = div(r, h),
    z = mul(k, U),
    s = add(p, 1);
  const weightDilation = monomialDilation(weight, degree, parameters);
  const logOnRays = add(["Ln", ["Abs", c]], mul(xn[2], ["Ln", ["Abs", "x"]]));
  let j = "j";
  while (parameters.includes(j)) j += "1";
  const sum = (body: Formula, lo: number, hi: Formula): Formula => [
    "Sum",
    body,
    ["Limits", j, lo, hi],
  ];
  const integer: Formula = ["Element", p, "Integers"],
    nonnegative: Formula = ["GreaterEqual", p, 0];
  const logAbs = (f: Formula): Formula => ["Ln", ["Abs", f]];
  const N = sub(neg(p), 1);
  const falling = div(fact(p), fact(sub(p, j))),
    ratio = div(neg(h), r);
  // Preserve the submitted real power on negative bases and avoid 0^0
  // in the last term of the polynomial at a zero of U.
  const raised = mul(U, outer);
  const polynomialPower = split(["Equal", j, p], 1, pow(U, sub(p, j)));
  const polyTerm = mul(mul(falling, pow(ratio, j)), polynomialPower);
  const negativeTerm = div(mul(fact(sub(j, 1)), pow(k, sub(N, j))), pow(U, j));
  const eiTerm = mul(mul(["Exp", neg(z)], pow(k, N)), ["ExpIntegralEi", z]);
  function value(): Formula {
    const flat = mul(outer!, split(zero(r), mul(V, logAbs("x")), div(V, r)));
    const pure = mul(div(V, h), split(zero(s), logAbs(U), div(raised, s)));
    const finite = mul(div(V, r), sum(polyTerm, 0, p));
    const poles = mul(
      div(V, mul(h, fact(N))),
      sub(eiTerm, sum(negativeTerm, 1, N)),
    );
    const kummer = mul(div(mul(V, raised), mul(h, s)), [
      "Hypergeometric1F1",
      1,
      add(s, 1),
      neg(z),
    ]);
    return split(
      zero(h),
      flat,
      split(
        zero(r),
        pure,
        split(integer, split(nonnegative, finite, poles), kummer),
      ),
    );
  }
  // Read each submitted branch before applying its differentiation rule.
  // Unused clauses may be arbitrary when the premise makes them unreachable.
  const open = (id: string): Verdict => ({
    status: "unchecked",
    open: [id],
    reason:
      "The submitted logarithmic primitive has an open domain or derivative obligation.",
  });
  const positive = (f: Formula): Formula => ["Greater", f, 0];
  const uPositive = positive(U),
    uNegative = positive(neg(U));
  type Premise = { id: string; condition: Formula };
  const declaration = (id: string, condition: Formula): Premise => ({
    id,
    condition,
  });
  const required = declaration("log-positive", positive(argument));
  const declarations = [
    declaration("positive-x", positive("x")),
    declaration("positive-log-scale", positive(c)),
    declaration("positive-weight-scale", positive(g)),
    declaration("positive-log-power-base", uPositive),
    declaration("negative-log-power-base", uNegative),
    declaration("integer-log-power", integer),
    required,
  ];
  // The added quotient, nested-power and unweighted encodings are replayed on
  // open components. Preserve the earlier request and its binding verbatim.
  const legacyWeight =
    node(weight, "Power", 2) &&
    scalar(weight[2]) &&
    other(weight[1], "Multiply", "x") !== undefined;
  const regular =
    node(input, "Multiply", 2) && legacyWeight && node(U, "Add", 2) && scalar(p)
      ? []
      : [
          declaration("regular-coordinate", ["NotEqual", "x", 0]),
          ...(g === 1
            ? []
            : [declaration("positive-weight-scale", positive(g))]),
          ...(!Number.isSafeInteger(p) || Number(p) < 0
            ? [declaration("regular-log-power", ["NotEqual", U, 0])]
            : []),
        ];
  function assess(
    candidate: Formula,
    premises: Premise[],
    integers: readonly string[],
  ): Verdict {
    const used = new Set([required.id]);
    for (const guard of regular) {
      if (!premises.some((g) => same(g.condition, guard.condition)))
        return open(guard.id);
      used.add(premises.find((g) => same(g.condition, guard.condition))!.id);
    }
    // Coefficient and power encodings issued by earlier versions remain
    // checkable under their original signed-base restrictions.
    const signedBase = premises.find(
      (g) => same(g.condition, uPositive) || same(g.condition, uNegative),
    );
    const integral =
      Number.isSafeInteger(p) ||
      (typeof p === "string" && integers.includes(p));
    const legacy = () => {
      if (!signedBase) return false;
      if (same(signedBase.condition, uNegative) && !integral) {
        const guard = premises.find((g) => same(g.condition, integer));
        if (!guard) return false;
        used.add(guard.id);
      }
      used.add(signedBase.id);
      return true;
    };
    function raisedMatches(actual: Formula | undefined) {
      return same(actual, raised) || (same(actual, pow(U, s)) && legacy());
    }
    const hParts = parts(candidate, zero(h));
    if (!hParts) return open("constant_log_phase");
    const flat = other(hParts.yes, "Multiply", outer!);
    const flatR = flat === undefined ? undefined : parts(flat, zero(r));
    if (
      !flatR ||
      !same(other(flatR.yes, "Multiply", V), logAbs("x")) ||
      !same(flatR.no, div(V, r))
    )
      return open("constant_phase_power_or_log");
    const rParts = parts(hParts.no, zero(r));
    if (!rParts) return open("zero_weight_exponent");
    const pure = other(rParts.yes, "Multiply", div(V, h));
    const pureP = pure === undefined ? undefined : parts(pure, zero(s));
    if (
      !pureP ||
      !same(pureP.yes, logAbs(U)) ||
      !node(pureP.no, "Divide", 2) ||
      !same(pureP.no[2], s) ||
      !raisedMatches(pureP.no[1])
    )
      return open("logarithmic_substitution");
    const powers = parts(rParts.no, integer);
    const integersCase = powers && parts(powers.yes, nonnegative);
    if (!powers || !integersCase) return open("exponent_cases");
    function checkSum(term: Formula, lo: number, hi: Formula) {
      if (node(term, "Sum", 2) && same(term[2], ["Limits", j, lo, hi]))
        return term[1];
    }
    const polynomial = other(integersCase.yes, "Multiply", div(V, r));
    const term =
      polynomial === undefined ? undefined : checkSum(polynomial, 0, p);
    const coeff =
      term === undefined
        ? undefined
        : (other(term, "Multiply", polynomialPower) ??
          (node(term, "Multiply", 2) &&
          same(term[2], pow(U, sub(p, j))) &&
          legacy()
            ? term[1]
            : undefined));
    if (
      coeff === undefined ||
      !same(other(coeff, "Multiply", pow(ratio, j)), falling)
    )
      return open("integration_by_parts_coefficients");
    const poleBranch = other(
      integersCase.no,
      "Multiply",
      div(V, mul(h, fact(N))),
    );
    if (
      !poleBranch ||
      !node(poleBranch, "Subtract", 2) ||
      !same(poleBranch[1], eiTerm) ||
      !same(checkSum(poleBranch[2], 1, N), negativeTerm)
    )
      return open("negative_integer_ei_recurrence");
    if (!integral) {
      const hypergeometric: Formula = [
        "Hypergeometric1F1",
        1,
        add(s, 1),
        neg(z),
      ];
      const prefactor = other(powers.no, "Multiply", hypergeometric);
      if (
        prefactor === undefined ||
        !node(prefactor, "Divide", 2) ||
        !same(prefactor[2], mul(h, s)) ||
        !node(prefactor[1], "Multiply", 2) ||
        !same(prefactor[1][1], V) ||
        !raisedMatches(prefactor[1][2])
      ) {
        const premise = premises.find((g) => same(g.condition, integer));
        if (!premise) return open("kummer_derivative");
        used.add(premise.id);
      }
    }
    return {
      status: "proven",
      used: [...used],
      reason:
        "U′=h/x and V′=rV/x reduce the derivative check to h F′+r F=U^p. At h=0 or r=0 the power and logarithm branches give the identity directly. For integral p the finite sums telescope by integration by parts, with Ei′(z)=exp(z)/z for the pole. For nonintegral p, the Kummer series has no parameter pole and the identity follows coefficientwise using the original real power U^p. At U=0 and p>0 its prefactor U·U^p has zero difference quotient on each admitted side. At an admitted x=0 the log phase is constant and m≥0, so the regular weight primitive differentiates there.",
      artifact: {
        weightDilation,
        logarithmOnEachHalfLine: logOnRays,
        raisedPower: raised,
        substitution: U,
        h,
        r,
        integerRecurrence: "c[0]=1, c[j+1]=−(p−j) h c[j]/r",
        negativeRecurrence: "I[1]=Ei(kU), I[t+1]=(k I[t]−exp(kU)/U^t)/t",
        kummerSeries: "M(1,s+1,−z) has coefficient (−1)^j/(s+1)_j",
        identity: "https://dlmf.nist.gov/13.2.E2",
      },
    };
  }
  function requestedPremises(available: readonly Formula[]) {
    return available
      .filter((f, i) => available.findIndex((g) => same(g, f)) === i)
      .map(
        (condition, i) =>
          declarations.find((g) => same(g.condition, condition)) ??
          declaration("premise-" + (i + 1), condition),
      );
  }
  async function result(
    candidate: Formula,
    raw: unknown,
    receipt: Receipt,
    available: readonly Formula[] = [],
    integers: readonly string[] = [],
  ) {
    const { variables, dictionaries } = realContext(
      ["x", ...parameters],
      integers,
    );
    const requested = requestedPremises(available);
    for (const guard of [required, ...regular])
      if (!requested.some((g) => same(g.condition, guard.condition)))
        requested.push(guard);
    const trace = await makeTrace(
      mathExpression(input),
      mathExpression(candidate),
      raw,
      receipt,
      "integrate",
      "derivative_equals_input",
      assess(candidate, requested, integers),
      "check logarithmic substitution and integration-by-parts coefficients",
      variables,
      dictionaries,
      "x",
      requested.map((g) => ({
        id: g.id,
        expression: mathExpression(g.condition),
      })),
    );
    return { value: candidate, trace };
  }
  return {
    value,
    result,
    assess,
    guardIds: (available: readonly Formula[]) =>
      requestedPremises(available).map((g) => g.id),
  };
}
