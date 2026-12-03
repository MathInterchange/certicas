import { SparsePolynomial, SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { literal, type Formula } from "./logarithmic.ts";
import {
  format,
  parseCoefficient,
  rational,
  times,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";
import { mathExpression, realContext } from "./mathjson.ts";

export type SumRequest = {
  index: string;
  upper: string;
  coefficients: readonly (number | string)[];
  ratio: number | string;
};
const nat = (name: string) =>
  typeof name === "string" &&
  /^[A-Za-z][A-Za-z0-9_]*$/.test(name) &&
  !["Pi", "True", "False", "ImaginaryUnit", "ExponentialE"].includes(name) &&
  name !== "Geometric" &&
  name !== "PositiveInfinity";
const eq = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);

// Forward substitution in a sparse polynomial, used for the backward difference and the initial value.
function substitute(
  p: SparsePolynomial,
  x: SparsePolynomial,
  weight: SparsePolynomial,
) {
  return p.terms.reduce(
    (sum, [[i, j], c]) => sum.add(x.pow(i).mul(weight.pow(j)).scale(c)),
    p.ring.constant(0),
  );
}

function requestData(request: SumRequest) {
  const { index, upper, coefficients } = request;
  const infinite = upper === "PositiveInfinity";
  if (!nat(index) || (!infinite && (!nat(upper) || index === upper)))
    throw RangeError("Expected distinct index and upper bound names");
  if (
    !Array.isArray(coefficients) ||
    !coefficients.length ||
    coefficients.length > 33
  )
    throw RangeError(
      "Expected coefficients of a polynomial of degree at most 32",
    );
  const ratio = parseCoefficient(request.ratio);
  const [a, b] = ratio;
  if (a <= 0n || (infinite && a >= b))
    throw RangeError(
      "The ratio must be positive and an infinite sum requires a ratio below one",
    );
  const base = literal(ratio);
  if (base === undefined)
    throw RangeError("Ratio exceeds the expression budget");
  const boundRing = new SparseRing([index], "lex");
  const polynomial = polynomialFormula(
    boundRing.fromTerms(coefficients.map((c, i) => [[i], c])),
  );
  if (polynomial === undefined)
    throw RangeError("Summand exceeds the expression budget");
  const body: Formula =
    a === b ? polynomial : ["Multiply", polynomial, ["Power", base, index]];
  const input: Formula = ["Sum", body, ["Limits", index, 1, upper]];
  return { base, ratio, input, infinite };
}
export function sumInput(request: SumRequest) {
  return requestData(request).input;
}
export function polynomialGeometricSum(request: SumRequest) {
  const { index, upper, coefficients } = request;
  const { base, ratio, input, infinite } = requestData(request);
  const [a, b] = ratio;
  const variable = infinite ? index : upper;
  const ring = new SparseRing([variable, "Geometric"], "lex");
  const P = ring.fromTerms(coefficients.map((c, i) => [[i, 0], c]));
  const n = ring.generator(variable),
    one = ring.constant(1),
    zero = ring.constant(0);
  const g = a === b ? one : ring.generator("Geometric");
  const inverse = rational(b, a),
    previous = n.sub(one);
  const diff = (p: SparsePolynomial) =>
    p.sub(substitute(p, previous, g.scale(inverse)));
  // Seek a polynomial T with T(n) - T(n-1)/r = P(n).
  let residual = P,
    T = zero;
  while (residual.terms.length) {
    const [[[degree], c]] = residual.terms;
    const k = degree + Number(a === b);
    const lead = a === b ? rational(1n, BigInt(k)) : rational(a, a - b);
    const term = n.pow(k).scale(times(c, lead));
    const next = residual.sub(
      term.sub(substitute(term, previous, one).scale(inverse)),
    );
    if (next.terms.length && next.terms[0][0][0] >= degree)
      throw Error("Polynomial summation did not lower the degree");
    T = T.add(term);
    residual = next;
  }
  const initial = substitute(T, zero, one);
  const finite = g.mul(T).sub(initial);
  const replaceWeight = (f: Formula): Formula => {
    if (f === "Geometric") return ["Power", base, upper];
    return typeof f === "object" ? [f[0], ...f.slice(1).map(replaceWeight)] : f;
  };
  const candidate = polynomialFormula(infinite ? zero.sub(initial) : finite);
  if (candidate === undefined)
    throw RangeError("Sum exceeds the expression budget");
  const value = replaceWeight(candidate);
  function lift(f: Formula): Formula | undefined {
    if (typeof f === "string") return !infinite && f === upper ? f : undefined;
    if (typeof f === "number") return Number.isSafeInteger(f) ? f : undefined;
    if (!Array.isArray(f)) return;
    if (
      !infinite &&
      f[0] === "Power" &&
      f.length === 3 &&
      eq(f[1], base) &&
      f[2] === upper
    )
      return a === b ? 1 : "Geometric";
    const children = f.slice(1).map(lift);
    if (children.some((v) => v === undefined)) return;
    return [f[0], ...(children as Formula[])];
  }
  function assess(proposal: Formula): Verdict {
    const lifted = lift(proposal);
    const actual = lifted === undefined ? undefined : expand(ring, lifted);
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason: "An exact summation obligation remains open.",
      open: [id],
    });
    if (!actual) return open("exact_candidate_representation");
    const cumulative = infinite ? finite : actual;
    if (
      !substitute(cumulative, zero, one).equals(zero) ||
      !diff(cumulative).equals(P.mul(g))
    ) {
      if (!infinite) {
        let total = zero,
          weight = one;
        for (let k = 0; k <= 16; k++) {
          const at = ring.constant(k);
          if (k) {
            weight = weight.scale(ratio);
            total = total.add(substitute(P, at, one).mul(weight));
          }
          if (!substitute(actual, at, weight).equals(total))
            return {
              status: "refuted",
              reason:
                "Direct exact summation at the stated upper bound disagrees with the proposal.",
              point: { [upper]: { numerator: String(k), denominator: "1" } },
              used: ["nonnegative-upper"],
              artifact: { directSum: total.toJSON() },
            };
        }
      }
      return open("initial_value_and_difference");
    }
    if (infinite && !actual.equals(zero.sub(initial)))
      return open("limit_of_partial_sums");
    return {
      status: "proven",
      used: infinite ? [] : ["nonnegative-upper"],
      reason: infinite
        ? "The verified finite difference reconstructs every partial sum. A polynomial times a positive geometric sequence of ratio below one tends to zero."
        : "The submitted expression vanishes at zero and its exact backward difference equals the summand. Induction gives the sum for every nonnegative integer upper bound.",
      artifact: {
        ratio: format(ratio),
        partialSum: cumulative.toJSON(),
        telescopingPolynomial: T.toJSON(),
        absoluteConvergence: infinite || undefined,
      },
    };
  }
  return { value, input, assess, infinite };
}

async function checkedSum(
  p: ReturnType<typeof polynomialGeometricSum>,
  request: SumRequest,
  value: Formula,
  receipt: Receipt,
  raw?: unknown,
) {
  const names = p.infinite ? [request.index] : [request.index, request.upper];
  const { variables, dictionaries } = realContext(names, names);
  const premises = p.infinite
    ? []
    : [
        {
          id: "nonnegative-upper",
          expression: {
            latex: request.upper + "\\ge 0",
            source: {
              syntax: "MathJSON",
              text: JSON.stringify(["GreaterEqual", request.upper, 0]),
            },
          },
        },
      ];
  const input = {
    ...mathExpression(p.input),
    latex:
      "\\sum_{" +
      request.index +
      "=1}^{" +
      (p.infinite ? "\\infty" : request.upper) +
      "}" +
      mathExpression(p.input[1]).latex,
  };
  const trace = await makeTrace(
    input,
    mathExpression(value),
    raw ?? value,
    receipt,
    "sum",
    "defined_and_equal",
    p.assess(value),
    "polynomial backward difference and initial value",
    variables,
    dictionaries,
    undefined,
    premises,
  );
  return { value, trace };
}

export function sumResult(
  request: SumRequest,
  proposal: Formula,
  receipt: Receipt,
  raw?: unknown,
) {
  return checkedSum(
    polynomialGeometricSum(request),
    request,
    proposal,
    receipt,
    raw,
  );
}

export function sumPolynomialGeometric(request: SumRequest) {
  const p = polynomialGeometricSum(request);
  return checkedSum(p, request, p.value, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    command: "sumPolynomialGeometric(" + JSON.stringify(request) + ")",
    representation: "polynomial-geometric sum",
    premises: request.upper === "PositiveInfinity" ? [] : ["nonnegative-upper"],
  });
}
