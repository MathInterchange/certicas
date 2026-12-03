import { SparseRing, SparsePolynomial, nonzeroPoint } from "./sparse.ts";
import {
  rational,
  times,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { literal, type Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

// Map only declared symbolic atoms into the ring. Reject every other free name.
export function renameAtoms(f: Formula, atoms: Map<string, Formula>): Formula {
  const atom = atoms.get(JSON.stringify(f));
  if (atom !== undefined) return atom;
  if (typeof f === "number") return f;
  if (typeof f !== "object" || !Array.isArray(f)) return "?";
  return [f[0], ...f.slice(1).map((a) => renameAtoms(a, atoms))];
}

// Real functions may have holes that disappear on simplification. Accept only
// division by nonzero constants and positive integer powers in this fragment.
function expandUnchecked(
  ring: SparseRing,
  f: Formula,
): SparsePolynomial | undefined {
  if (typeof f === "number")
    return Number.isSafeInteger(f) ? ring.constant(f) : undefined;
  if (typeof f === "string")
    return ring.variables.includes(f) ? ring.generator(f) : undefined;
  if (!Array.isArray(f)) return;
  const [op, a, b] = f;
  if (
    !["Add", "Subtract", "Multiply", "Divide", "Power", "Negate"].includes(
      op,
    ) ||
    f.length !== (op === "Negate" ? 2 : 3)
  )
    return;
  const l = expandUnchecked(ring, a);
  if (!l) return;
  if (op === "Negate") return l.scale([-1n, 1n]);
  if (op === "Power")
    return typeof b === "number" && b >= 1 && b <= 64 && Number.isInteger(b)
      ? l.pow(b)
      : undefined;
  const r = expandUnchecked(ring, b);
  if (!r) return;
  if (op === "Add") return l.add(r);
  if (op === "Subtract") return l.sub(r);
  if (op === "Multiply") return l.mul(r);
  if (r.terms.length === 1 && r.terms[0][0].every((e) => e === 0)) {
    const [n, d] = r.terms[0][1];
    return l.scale(rational(d, n));
  }
}

export function expand(ring: SparseRing, f: Formula) {
  try {
    return expandUnchecked(ring, f);
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
  }
}

export function coefficientX(p: SparsePolynomial, n: number) {
  return new SparsePolynomial(
    p.ring,
    p.terms
      .filter(([v]) => v[0] === n)
      .map(([v, c]) => [[0, ...v.slice(1)], c]),
  );
}

export function differentiateAxis(v: SparsePolynomial, axis: number) {
  if (!Number.isInteger(axis) || axis < 0 || axis >= v.ring.variables.length)
    throw RangeError("Unknown differentiation axis");
  return new SparsePolynomial(
    v.ring,
    v.terms
      .filter(([e]) => e[axis] > 0)
      .map(([e, c]) => [
        e.map((degree, j) => degree - Number(j === axis)),
        times(c, [BigInt(e[axis]), 1n]),
      ]),
  );
}
export function differentiateX(v: SparsePolynomial) {
  return differentiateAxis(v, 0);
}
export function polynomialFormula(
  p: SparsePolynomial,
  integrateX = false,
): Formula | undefined {
  let sum: Formula = 0;
  for (const [powers, c] of p.terms) {
    if (integrateX && powers[0] >= 64) return;
    let term = literal(
      integrateX ? times(c, rational(1n, BigInt(powers[0] + 1))) : c,
    );
    if (term === undefined) return;
    for (const [i, name] of p.ring.variables.entries()) {
      const e = powers[i] + Number(integrateX && i === 0);
      if (!e) continue;
      const power: Formula = e === 1 ? name : ["Power", name, e];
      term = term === 1 ? power : ["Multiply", term, power];
    }
    sum = sum === 0 ? term : ["Add", sum, term];
  }
  return sum;
}

export function polynomialPrimitive(
  input: Formula,
  parameters: readonly string[],
) {
  const ring = new SparseRing(["x", ...parameters], "lex");
  const p = expand(ring, input);
  if (!p) return;
  const original = p;
  function value(): Formula | undefined {
    return polynomialFormula(original, true);
  }
  function assess(candidate: Formula): Verdict {
    const unresolved: Verdict = {
      status: "unchecked",
      reason:
        "Candidate outside the bounded polynomial fragment over the declared real parameters",
      open: ["definedness_and_derivative"],
    };
    try {
      const v = expand(ring, candidate);
      if (!v) return unresolved;
      const derivative = differentiateX(v);
      const residual = derivative.sub(original);
      if (residual.terms.length)
        return {
          status: "refuted",
          reason:
            "The derivative has a nonzero polynomial residual at an exact integer assignment",
          point: nonzeroPoint(residual),
          artifact: { residual: residual.toJSON() },
        };
      return {
        status: "proven",
        reason:
          "Polynomial differentiation in the bound variable gives the input coefficient by coefficient for every assignment to the real parameters.",
        artifact: { derivative: derivative.toJSON(), parameters },
      };
    } catch (e) {
      if (e instanceof RangeError) return unresolved;
      throw e;
    }
  }
  return { value, assess };
}
