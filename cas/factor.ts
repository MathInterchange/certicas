import {
  assessInteger,
  integerProposal,
  type IntegerValue,
} from "./integer.ts";
import { makeTrace, type Receipt } from "./trace.ts";

export const kernelVersion = "0.1.0";
export async function integerResult(
  n: bigint,
  value: IntegerValue,
  raw: unknown,
  receipt: Receipt,
) {
  const verdict = assessInteger(n, value);
  const latex =
    [
      ...value.factors.map(([p, e]) => (e === 1 ? p : p + "^{" + e + "}")),
      ...value.unresolved,
    ].join("\\cdot ") || "1";
  const trace = await makeTrace(
    { latex: String(n), source: { syntax: "integer", text: String(n) } },
    {
      latex,
      source: { syntax: "prime-powers-json", text: JSON.stringify(value) },
    },
    raw,
    receipt,
    "factor",
    "complete_prime_factorization",
    verdict,
    "integer product and Lucas or exhaustive trial division",
  );
  return { value, trace };
}

export {
  QQ,
  ZZ,
  GF,
  quadraticExtension,
  polynomialRing,
} from "../prototypes/polynomial-factorization/rings.ts";
import { PolynomialElement } from "../prototypes/polynomial-factorization/rings.ts";
export { SparseRing } from "./sparse.ts";
import { SparsePolynomial } from "./sparse.ts";
import { sparseFactor } from "./sparse-factor.ts";
export async function factor(n: bigint | PolynomialElement | SparsePolynomial) {
  if (n instanceof SparsePolynomial) return sparseFactor(n);
  if (n instanceof PolynomialElement) {
    const { polynomialResult } = await import("./polynomial.ts");
    return polynomialResult(n);
  }
  if (typeof n !== "bigint" || n < 1n)
    throw RangeError("Expected a positive bigint");
  const { value, raw } = await integerProposal(n);
  return integerResult(n, value, raw, {
    id: "kernel",
    engine: "checked-cas",
    version: kernelVersion,
    command: "factor(" + n + ")",
    representation: "bigint",
  });
}

export { sumPolynomialGeometric } from "./summation.ts";
export { solveLinearIVP, checkLinearIVP } from "./linear-ivp.ts";
export { solveLinearSystem, checkLinearSystem } from "./linear-system.ts";
export {
  integrate,
  primitiveResult,
  type IntegrationContext,
} from "./integrate.ts";
export {
  polynomialInvariant,
  checkInvariant,
  type InvariantProblem,
} from "./elimination.ts";
export { partitions, checkPartitionCount } from "./partitions.ts";
export {
  solveSurd,
  checkSurd,
  type SurdProblem,
  type SurdValue,
} from "./periodic-sqrt.ts";
export { checkedOperation } from "./compute.ts";
export { classicalPde } from "./classical-pde.ts";
export { brusselatorResult } from "./brusselator.ts";
export { firstOrderStudy } from "./first-order-study.ts";
export { realAlgebra } from "./real-algebra.mjs";
export { proposeGroebner, verifyGroebner } from "./groebner.ts";
export { assessRurLifting } from "./rur.mjs";
export { pendulumPeriod } from "./pendulum-period.mjs";
export { combinatorialSeries } from "./combinatorial-series.ts";
export { airyStudy } from "./airy-study.ts";
export { checkedRequest } from "./checked-request.mjs";
