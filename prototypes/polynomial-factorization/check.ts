// This verifier never calls the proposing engine.
import { nthRoot } from "../integer-factorization/math.ts";
import {
  add,
  coefficients,
  evaluate,
  format,
  maxDegree,
  multiply,
  one,
  rational,
  times,
  zero,
  type Polynomial,
  type Rational,
} from "./polynomial.ts";

class Unsupported extends Error {}

function integer(expr: unknown): bigint {
  if (typeof expr === "number" && Number.isSafeInteger(expr))
    return BigInt(expr);
  if (
    expr &&
    typeof expr === "object" &&
    "num" in expr &&
    typeof expr.num === "string" &&
    /^-?\d+$/.test(expr.num)
  )
    return BigInt(expr.num);
  throw new Unsupported("Expected an exact MathJSON integer");
}

function exponent(expr: unknown): number {
  const n = integer(expr);
  if (n < 0n || n > BigInt(maxDegree))
    throw new Unsupported("Exponent outside 0..64");
  return Number(n);
}

function power(p: Polynomial, n: number): Polynomial {
  if (!n && p.length === 1 && !p[0][0])
    throw new Unsupported("Indeterminate zero to the zero power");
  let result = [one];
  while (n > 0) {
    if (n % 2) result = multiply(result, p);
    n = Math.floor(n / 2);
    if (n) p = multiply(p, p);
  }
  return result;
}

function expand(expr: unknown): Polynomial {
  if (expr === "x") return [zero, one];
  if (!Array.isArray(expr)) return [[integer(expr), 1n]];
  const [op, ...args] = expr;
  if (op === "Add" && args.length) return args.map(expand).reduce(add);
  if (op === "Multiply" && args.length)
    return args.map(expand).reduce(multiply);
  if (op === "Negate" && args.length === 1)
    return multiply([[-1n, 1n]], expand(args[0]));
  if (op === "Subtract" && args.length === 2)
    return add(expand(args[0]), expand(["Negate", args[1]]));
  if (op === "Power" && args.length === 2)
    return power(expand(args[0]), exponent(args[1]));
  if (op === "Square" && args.length === 1) return power(expand(args[0]), 2);
  if ((op === "Divide" || op === "Rational") && args.length === 2) {
    const d = expand(args[1]);
    if (d.length !== 1 || !d[0][0])
      throw new Unsupported("Expected a nonzero constant denominator");
    return multiply(expand(args[0]), [rational(d[0][1], d[0][0])]);
  }
  throw new Unsupported(
    "Outside the supported polynomial MathJSON subset: " + op,
  );
}

/** Read a MathJSON polynomial in x within the verifier's exact bounded fragment. */
export function asRationalPolynomial(expr: unknown): Polynomial | undefined {
  try {
    return expand(expr);
  } catch (error) {
    if (error instanceof Unsupported || error instanceof RangeError) return;
    throw error;
  }
}

type Factor = { polynomial: Polynomial; multiplicity: number };

function splitProduct(expr: unknown): Factor[] {
  if (Array.isArray(expr)) {
    if (expr[0] === "Multiply" && expr.length > 1)
      return expr.slice(1).flatMap(splitProduct);
    if (expr[0] === "Negate" && expr.length === 2) {
      return [
        { polynomial: [[-1n, 1n]], multiplicity: 1 },
        ...splitProduct(expr[1]),
      ];
    }
    if (expr[0] === "Power" && expr.length === 3) {
      const n = exponent(expr[2]);
      if (n > 0)
        return splitProduct(expr[1]).map(({ polynomial, multiplicity }) => {
          if (n * multiplicity > maxDegree)
            throw new Unsupported("Multiplicity exceeds 64");
          return { polynomial, multiplicity: n * multiplicity };
        });
    }
  }
  return [{ polynomial: expand(expr), multiplicity: 1 }];
}

function irreducibility(p: Polynomial) {
  if (p.length === 2) return { status: "proven", method: "linear" };
  if (p.length === 3) {
    const [c, b, a] = p;
    const discriminant = add([times(b, b)], [times([-4n, 1n], times(a, c))])[0];
    const [n, d] = discriminant;
    const square =
      n === 0n ||
      (n > 0n && nthRoot(n, 2) ** 2n === n && nthRoot(d, 2) ** 2n === d);
    return {
      status: square ? "reducible" : "proven",
      method: "discriminant",
      discriminant: format(discriminant),
    };
  }
  if (p.length === 4) {
    // A cubic with good reduction and no root modulo a prime is irreducible over Q.
    for (const prime of [2n, 3n, 5n, 7n, 11n, 13n, 17n, 19n, 23n, 29n, 31n]) {
      if (p.some(([, d]) => d % prime === 0n) || p[3][0] % prime === 0n)
        continue;
      let hasRoot = false;
      for (let x = 0n; x < prime; x++) {
        if (evaluate(p, x)[0] % prime === 0n) {
          hasRoot = true;
          break;
        }
      }
      if (!hasRoot)
        return {
          status: "proven",
          method: "rootless cubic reduction",
          prime: String(prime),
        };
    }
  }
  return { status: "unchecked" };
}

export function checkProposal(input: unknown, proposal: unknown) {
  const expected = coefficients(input);
  try {
    const pieces = splitProduct(proposal);
    let product = [one];
    let unit: Rational = one;
    for (const { polynomial, multiplicity } of pieces) {
      const term = power(polynomial, multiplicity);
      product = multiply(product, term);
      if (polynomial.length === 1) unit = times(unit, term[0]);
    }
    if (
      product.length !== expected.length ||
      product.some((q, i) => format(q) !== format(expected[i]))
    ) {
      // Distinct polynomials of maximum degree d differ at one of 0,...,d.
      for (let i = 0; i < Math.max(product.length, expected.length); i++) {
        const x = BigInt(i),
          before = format(evaluate(expected, x)),
          after = format(evaluate(product, x));
        if (before !== after)
          return {
            identity: "refuted",
            counterexample: { x: String(x), before, after },
          };
      }
      throw Error("Missing witness for unequal polynomials");
    }
    if (expected.length === 1 && !expected[0][0]) {
      return {
        identity: "proven",
        factorization: "undefined",
        reason: "Zero has no irreducible factorization",
      };
    }
    const factors = pieces
      .filter((f) => f.polynomial.length > 1)
      .map((f) => ({
        coefficients: f.polynomial.map(format),
        multiplicity: f.multiplicity,
        irreducibility: irreducibility(f.polynomial),
      }));
    const factorization = factors.every(
      (f) => f.irreducibility.status === "proven",
    )
      ? "complete"
      : "partial";
    return { identity: "proven", factorization, scalar: format(unit), factors };
  } catch (error) {
    if (error instanceof Unsupported || error instanceof RangeError) {
      return { identity: "unchecked", reason: error.message };
    }
    throw error;
  }
}
