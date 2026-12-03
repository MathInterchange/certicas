import type { Formula } from "./logarithmic.ts";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import type { Verdict } from "./trace.ts";

type Binomial = { constant: Formula; coefficient: Formula; exponent: Formula };
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
export function binomialCoefficient(
  { constant: a, coefficient: b, exponent: p }: Binomial,
  i: string,
): Formula {
  // At i=0 or i=p the constant monomial is 1, including a zero base.
  const monomial = (base: Formula, k: Formula): Formula => [
    "Which",
    ["Equal", k, 0],
    1,
    "True",
    ["Power", base, k],
  ];
  return mul(
    ["Binomial", p, i],
    mul(monomial(a, ["Subtract", p, i]), monomial(b, i)),
  );
}
export function finiteBinomialSum(
  parameters: readonly string[],
  first: Binomial,
  second: Binomial,
  n: Formula,
  r: Formula,
  e: Formula,
  f: Formula,
  weight?: { base: Formula; exponent: Formula; original: Formula },
) {
  const exponents = [
    first.exponent,
    second.exponent,
    n,
    r,
    ...(weight ? [weight.exponent] : []),
  ];
  const orders = [first.exponent, second.exponent];
  if (
    orders.some(
      (v) =>
        typeof v !== "string" &&
        !(typeof v === "number" && Number.isSafeInteger(v) && v >= 0),
    )
  )
    return;
  const legacyAllowed = exponents.every(
    (v) =>
      typeof v === "string" ||
      (typeof v === "number" && Number.isSafeInteger(v) && v > 0),
  );
  const orderNames = [
    ...new Set(orders.filter((v): v is string => typeof v === "string")),
  ];
  const names = [
    ...new Set(exponents.filter((v): v is string => typeof v === "string")),
  ];
  let i = "i",
    j = "j";
  while (parameters.includes(i)) i += "1";
  while (parameters.includes(j)) j += "1";
  const degree = add(weight?.exponent ?? 0, mul(n, add(i, j)));
  const weightCoefficient = weight
    ? (["Power", weight.base, weight.exponent] as Formula)
    : 1;
  const coeff = mul(
    weightCoefficient,
    mul(binomialCoefficient(first, i), binomialCoefficient(second, j)),
  );
  const primitive = (c: Formula, k: Formula): Formula =>
    mul(c, ["Divide", ["Power", "x", k], k]);
  const boundsI: Formula = ["Limits", i, 0, first.exponent],
    boundsJ: Formula = ["Limits", j, 0, second.exponent];
  const body = add(
    primitive(e, add(degree, 1)),
    primitive(f, add(add(degree, r), 1)),
  );
  const value: Formula = ["Sum", ["Sum", mul(coeff, body), boundsJ], boundsI];
  const indices = new SparseRing([...parameters, i, j], "lex");
  const expected = expand(indices, degree)!,
    extra = expand(indices, r)!;
  // Read the submitted numerator exponent and its divisor separately. The
  // derivative must cancel the divisor, and both surviving degrees must match.
  function term(v: Formula, c: Formula, shift: boolean) {
    if (
      !node(v, "Multiply", 2) ||
      !same(v[1], c) ||
      !node(v[2], "Divide", 2) ||
      !node(v[2][1], "Power", 2) ||
      v[2][1][1] !== "x"
    )
      return false;
    const k = expand(indices, v[2][1][2]),
      d = expand(indices, v[2][2]);
    return (
      k &&
      d &&
      k.equals(d) &&
      k.sub(indices.constant(1)).equals(shift ? expected.add(extra) : expected)
    );
  }
  // A finite binomial expansion needs only integral binomial orders. In
  // particular the weight must not be factored as g^m x^m on a negative ray.
  const k = add(i, j),
    z: Formula = ["Power", "x", n];
  const zk: Formula = ["Which", ["Equal", k, 0], 1, "True", ["Power", z, k]];
  const xWeight = weight ? mul("x", weight.original) : "x";
  const xMoment = mul(xWeight, zk),
    shifted = mul(xMoment, ["Power", "x", r]);
  const momentCoefficient = mul(
    binomialCoefficient(first, i),
    binomialCoefficient(second, j),
  );
  const logAbs: Formula = ["Ln", ["Abs", "x"]];
  function branchedMoment(xM: Formula, d: Formula): Formula {
    return [
      "Which",
      ["Equal", d, 0],
      mul(xM, logAbs),
      "True",
      ["Divide", xM, d],
    ];
  }
  const realBody = add(
    mul(e, branchedMoment(xMoment, add(degree, 1))),
    mul(f, branchedMoment(shifted, add(add(degree, r), 1))),
  );
  const realValue: Formula = [
    "Sum",
    ["Sum", mul(momentCoefficient, realBody), boundsJ],
    boundsI,
  ];
  function realTerm(v: Formula, c: Formula, shift: boolean) {
    if (
      !node(v, "Multiply", 2) ||
      !same(v[1], c) ||
      !node(v[2], "Which", 4) ||
      v[2][3] !== "True"
    )
      return false;
    const [, guard, resonance, , regular] = v[2];
    const xM = shift ? shifted : xMoment;
    if (
      !node(guard, "Equal", 2) ||
      guard[2] !== 0 ||
      !same(resonance, mul(xM, logAbs)) ||
      !node(regular, "Divide", 2) ||
      !same(regular[1], xM)
    )
      return false;
    const divisor = expand(indices, regular[2]),
      test = expand(indices, guard[1]);
    return (
      divisor &&
      test &&
      divisor.equals(test) &&
      divisor
        .sub(indices.constant(1))
        .equals(shift ? expected.add(extra) : expected)
    );
  }
  function assess(v: Formula, onRays = false): Verdict {
    if (
      node(v, "Sum", 2) &&
      same(v[2], boundsI) &&
      node(v[1], "Sum", 2) &&
      same(v[1][2], boundsJ)
    ) {
      const termPair = v[1][1];
      if (
        node(termPair, "Multiply", 2) &&
        same(termPair[1], onRays ? momentCoefficient : coeff) &&
        node(termPair[2], "Add", 2)
      ) {
        const [, a, b] = termPair[2];
        const checkTerm = onRays ? realTerm : term;
        if (
          (checkTerm(a, e, false) && checkTerm(b, f, true)) ||
          (checkTerm(b, e, false) && checkTerm(a, f, true))
        )
          return {
            status: "proven",
            reason: onRays
              ? "The nonnegative integer binomial orders give finite expansions. In each summand the original real powers are retained. For a moment M of degree δ, positive dilation gives (xM)′=(1+δ)M. Its resonant branch at δ=−1 uses xM log|x|. At an admitted origin the original variable powers have nonnegative degrees and the regular branch has the required derivative."
              : "The two finite binomial expansions recover the original polynomial factors. Each submitted monomial primitive has positive integer degree and its derivative cancels its divisor. The resulting identity holds on the whole real line, including zeros of either base.",
            artifact: {
              indices: [i, j],
              upperBounds: [first.exponent, second.exponent],
              firstMonomialDegree: degree,
              secondMonomialDegree: add(degree, r),
              domain: onRays ? "the original real power domain" : "R",
            },
          };
      }
    }
    return {
      status: "unchecked",
      reason:
        "The finite binomial summation bounds, coefficients or integrated monomial degrees do not match the input.",
      open: ["finite_binomial_sum_derivative"],
    };
  }
  return { names, orderNames, legacyAllowed, value, realValue, assess };
}
