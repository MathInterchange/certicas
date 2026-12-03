import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { binomialCoefficient } from "./binomial-finite-sum.ts";

type Binomial = { constant: Formula; coefficient: Formula; exponent: Formula };
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const node = (
  v: Formula,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const pow = (a: Formula, b: Formula): Formula => ["Power", a, b];
const eq = (a: Formula, b: Formula): Formula => ["Equal", a, b];
const branch = (g: Formula, l: Formula, r: Formula): Formula => [
  "Which",
  g,
  l,
  "True",
  r,
];
const cases = (v: Formula, g: Formula) =>
  node(v, "Which", 4) && same(v[1], g) && v[3] === "True"
    ? ([v[2], v[4]] as const)
    : undefined;
const logAbs = (a: Formula): Formula => div(["Ln", pow(a, 2)], 2);
const sum = (v: Formula, j: string, lo: number, hi: Formula): Formula => [
  "Sum",
  v,
  ["Limits", j, lo, hi],
];
const wholePower = (a: Formula, k: Formula) => branch(eq(k, 0), 1, pow(a, k));

// The numerator is a polynomial in z=x^n. Division about the pole rho
// reduces it to finitely many monomial moments plus one reciprocal moment.
export function binomialPoleMoment(
  parameters: readonly string[],
  z: Formula,
  n: Formula,
  numerator: Binomial,
  denominator: Binomial,
  e: Formula,
  f: Formula,
) {
  const { constant: a, coefficient: b, exponent: p } = numerator,
    { constant: c, coefficient: d } = denominator;
  const scalar = (v: Formula) =>
    Number.isSafeInteger(v) ||
    (typeof v === "string" && v !== "x" && parameters.includes(v));
  if (!same(z, pow("x", n)) || ![a, b, c, d, p, e, f, n].every(scalar)) return;
  if (
    denominator.exponent !== -1 ||
    !(
      typeof p === "string" ||
      (typeof p === "number" && Number.isSafeInteger(p) && p >= 0)
    )
  )
    return;
  let j = "j",
    k = "k";
  while (parameters.includes(j)) j += "1";
  while (parameters.includes(k)) k += "1";
  const rho = div(["Negate", c], d),
    oneOverN = div(1, n),
    u = div(["Negate", mul(d, z)], c);
  const coeff = binomialCoefficient(numerator, j);
  const M = (i: Formula): Formula => {
    const d = add(1, mul(n, i)),
      xz = mul("x", wholePower(z, i));
    return branch(eq(d, 0), mul(xz, logAbs("x")), div(xz, d));
  };
  const stationary = div(
    mul("x", mul(pow(add(a, b), p), add(e, f))),
    add(c, d),
  );
  const flatDen = div(
    sum(mul(coeff, add(mul(e, M(j)), mul(f, M(add(j, 1))))), j, 0, p),
    c,
  );
  function quotient(i: Formula): Formula {
    return sum(mul(wholePower(rho, sub(sub(i, 1), k)), M(k)), k, 0, sub(i, 1));
  }
  const divided = div(
    sum(
      mul(coeff, add(mul(e, quotient(j)), mul(f, quotient(add(j, 1))))),
      j,
      0,
      p,
    ),
    d,
  );
  const residue = mul(wholePower(add(a, mul(b, rho)), p), add(e, mul(f, rho)));
  const reciprocalFactor = div("x", mul(d, z));
  const centered = branch(
    eq(sub(1, n), 0),
    mul(reciprocalFactor, logAbs("x")),
    div(reciprocalFactor, sub(1, n)),
  );
  const integer: Formula = ["Element", oneOverN, "Integers"];
  // d/du [-log|1-u|-sum_{i=1}^{L-1} u^i/i] = u^(L-1)/(1-u).
  function logarithmicMoment(y: Formula, degree: Formula): Formula {
    return sub(
      ["Negate", logAbs(sub(1, y))],
      sum(div(pow(y, k), k), k, 1, sub(degree, 1)),
    );
  }
  const reflected = sub(1, oneOverN);
  const integerMoment = mul(
    div("x", mul(mul(n, c), pow(u, oneOverN))),
    branch(
      ["GreaterEqual", oneOverN, 1],
      logarithmicMoment(u, oneOverN),
      logarithmicMoment(div(1, u), reflected),
    ),
  );
  const chart: Formula = ["GreaterEqual", ["Re", u], 1];
  function gauss(index: Formula, arg: Formula): Formula {
    return ["Hypergeometric2F1", 1, index, add(index, 1), arg];
  }
  const exteriorScale = div(reciprocalFactor, sub(1, n)),
    interiorScale = div("x", c);
  const gaussMoment = branch(
    chart,
    mul(exteriorScale, gauss(reflected, div(1, u))),
    mul(interiorScale, gauss(oneOverN, u)),
  );
  const J = branch(
    eq(c, 0),
    centered,
    branch(integer, integerMoment, gaussMoment),
  );
  const regular = add(divided, mul(residue, J));
  const value = branch(
    eq("x", 0),
    0,
    branch(eq(n, 0), stationary, branch(eq(d, 0), flatDen, regular)),
  );
  function validGauss(
    term: Formula,
    index: Formula,
    arg: Formula,
    scale: Formula,
  ) {
    if (
      !node(term, "Multiply", 2) ||
      !same(term[1], scale) ||
      !node(term[2], "Hypergeometric2F1", 4)
    )
      return false;
    const [, alpha, beta, gamma, y] = term[2];
    return (
      ((same(alpha, 1) && same(beta, index)) ||
        (same(alpha, index) && same(beta, 1))) &&
      same(gamma, add(index, 1)) &&
      same(y, arg)
    );
  }
  function assess(
    candidate: Formula,
    available: readonly Formula[] = [],
    integers: readonly string[] = [],
  ): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      open: [id],
      reason:
        "A division coefficient, monomial resonance, or reciprocal branch differs from the original integrand.",
    });
    if (
      typeof p === "string" &&
      !(
        integers.includes(p) &&
        available.some(
          (g) => same(g, ["GreaterEqual", p, 0]) || same(g, ["Greater", p, 0]),
        )
      )
    )
      return open("nonnegative_integer_binomial_order");
    const origin = cases(candidate, eq("x", 0)),
      phase = origin && cases(origin[1], eq(n, 0)),
      slope = phase && cases(phase[1], eq(d, 0));
    if (
      !origin ||
      origin[0] !== 0 ||
      !phase ||
      !same(phase[0], stationary) ||
      !slope ||
      !same(slope[0], flatDen)
    )
      return open("zero_origin_exponent_or_slope");
    if (!node(slope[1], "Add", 2)) return open("finite_division");
    const [, poly, rem] = slope[1];
    if (
      !same(poly, divided) ||
      !node(rem, "Multiply", 2) ||
      !same(rem[1], residue)
    )
      return open("finite_division");
    const atPole = cases(rem[2], eq(c, 0)),
      index = atPole && cases(atPole[1], integer);
    if (
      !atPole ||
      !same(atPole[0], centered) ||
      !index ||
      !same(index[0], integerMoment)
    )
      return open("integer_reciprocal_moment");
    const charts = cases(index[1], chart);
    if (
      !charts ||
      !validGauss(charts[0], reflected, div(1, u), exteriorScale) ||
      !validGauss(charts[1], oneOverN, u, interiorScale)
    )
      return open("reciprocal_gauss_charts");
    return {
      status: "proven",
      reason:
        "For nonnegative integer p, the binomial theorem gives each numerator coefficient. Division at rho=−c/d uses (z^i−rho^i)/(z−rho)=Σ rho^(i−1−k) z^k, leaving exactly the original numerator evaluated at rho. Positive dilation gives each integrated monomial, with a logarithm at degree −1. The reciprocal for noninteger 1/n follows from the Gauss moment derivative on the two real charts separated by the input pole. For integer L=1/n the finite logarithmic sum differentiates to u^(L−1)/(1−u), using 1/u and degree 1−L when L<0. At an admitted origin n≥0 and the denominator is nonzero. For n>0 the direct Gauss or logarithmic branch gives x/c+o(x); all higher monomials vanish in the difference quotient.",
      artifact: {
        pole: rho,
        remainder: residue,
        innerPower: z,
        reciprocalIndex: oneOverN,
        gaussSeries: "(s)_k/(s+1)_k=s/(s+k)",
        integerRecurrence: "d[-log|1-u|-Σ u^i/i]/du=u^(L−1)/(1−u)",
      },
    };
  }
  return { value, assess, orderNames: typeof p === "string" ? [p] : [] };
}
