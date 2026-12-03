import { numberFieldFactors } from "./extensions.ts";
import type { PolynomialElement, Scalar } from "./rings.ts";

function divideByLinear(coefficients: Scalar[], root: Scalar) {
  const quotient = coefficients.slice(1);
  for (let i = quotient.length - 2; i >= 0; i--) {
    quotient[i] = coefficients[i + 1].add(root.mul(quotient[i + 1]));
  }
  return { quotient, remainder: coefficients[0].add(root.mul(quotient[0])) };
}

function finiteFactors(rest: Scalar[]) {
  const field = rest[0].parent,
    p = field.characteristic;
  const order = field.extension ? p * p : p;
  const factors = [];
  // Enumerate coordinates in the distinguished power basis, including in characteristic two.
  for (let k = 0n; k < order && rest.length > 1; k++) {
    const root = field.extension
      ? field.element([k % p, k / p])
      : field.element(k);
    let multiplicity = 0;
    while (rest.length > 1) {
      const { quotient, remainder } = divideByLinear(rest, root);
      if (!remainder.equals(0)) break;
      rest = quotient;
      multiplicity++;
    }
    if (multiplicity)
      factors.push({
        coefficients: [root.neg().toJSON(), "1"],
        multiplicity,
        irreducibility: { status: "proven", method: "linear" },
      });
  }
  if (rest.length > 1)
    factors.push({
      coefficients: rest.map((c) => c.toJSON()),
      multiplicity: 1,
      irreducibility:
        rest.length <= 4
          ? {
              status: "proven",
              method: "exhaustive root check",
              fieldSize: String(order),
            }
          : { status: "unchecked" },
    });
  return factors;
}

export function factorOverField(f: PolynomialElement) {
  const R = f.parent;
  const values = f.coefficients.map((c) => R.baseRing.element(c));
  const leading = values[values.length - 1];
  if (leading.equals(0))
    return {
      identity: "proven",
      factorization: "undefined",
      reason: "Zero has no irreducible factorization",
    };
  const monic = values.map((c) => c.div(leading));
  const factors = R.baseRing.characteristic
    ? finiteFactors(monic)
    : numberFieldFactors(monic);
  let product = R.constant(leading);
  for (const g of factors)
    product = product.mul(
      R.fromCoefficients(g.coefficients).pow(g.multiplicity),
    );
  if (!product.equals(f)) throw Error("Field product check failed");
  return {
    identity: "proven",
    scalar: leading.toJSON(),
    factors,
    factorization: factors.every((g) => g.irreducibility.status === "proven")
      ? "complete"
      : "partial",
  };
}
