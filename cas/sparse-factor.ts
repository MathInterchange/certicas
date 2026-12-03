import { modularIrreducibility } from "./modular-irreducibility.ts";
import { SparsePolynomial, nonzeroPoint, type SparseRing } from "./sparse.ts";
import {
  format,
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { makeTrace, type Verdict, type Receipt, type Json } from "./trace.ts";

// Construct Φ_n by exact division of T^n−1 by its proper cyclotomic divisors.
const cyclotomics: bigint[][] = [[1n]];
function cyclotomic(n: number) {
  for (let k = cyclotomics.length; k <= n; k++) {
    let f = Array<bigint>(k + 1).fill(0n);
    f[0] = -1n;
    f[k] = 1n;
    for (let d = 1; d < k; d++)
      if (k % d === 0) {
        const g = cyclotomics[d],
          q = Array<bigint>(f.length - g.length + 1).fill(0n);
        for (let j = q.length - 1; j >= 0; j--) {
          const coefficient = f[j + g.length - 1];
          q[j] = coefficient;
          for (let i = 0; i < g.length; i++) f[i + j] -= coefficient * g[i];
        }
        if (f.some((c) => c !== 0n)) throw Error("Cyclotomic division failed");
        f = q;
      }
    cyclotomics.push(f);
  }
  return cyclotomics[n];
}
export function cyclotomicCoefficients(n: number) {
  if (!Number.isSafeInteger(n) || n < 1 || n > 128)
    throw RangeError("Cyclotomic order exceeds bound");
  return cyclotomic(n).slice();
}
function lift(r: SparseRing, p: bigint[], i: number, j?: number) {
  return r.fromTerms(
    p.map((c, k) => [
      r.variables.map((_, v) => (v === i ? k : v === j ? p.length - 1 - k : 0)),
      c,
    ]),
  );
}
function* candidates(f: SparsePolynomial) {
  const r = f.ring;
  const degree = Math.max(
    ...f.terms.map(([v]) => v.reduce((a, b) => a + b, 0)),
  );
  const used = r.variables
    .map((_, i) => i)
    .filter((i) => f.terms.some(([v]) => v[i] > 0));
  for (const i of used) {
    const x = r.generator(r.variables[i]);
    for (let a = -8; a <= 8; a++)
      yield { g: x.sub(r.constant(a)), proof: "degree one" };
    for (const j of [undefined, ...used.filter((j) => j > i)]) {
      for (let n = 1; n <= Math.min(4 * degree + 2, 128); n++) {
        const p = cyclotomic(n);
        if (p.length - 1 > degree) continue;
        yield {
          g: lift(r, p, i, j),
          proof:
            j === undefined
              ? `cyclotomic polynomial Φ_${n}`
              : `homogenized Φ_${n} with no homogenizing-variable factor`,
        };
      }
    }
    for (const j of used.filter((j) => j > i)) {
      const product = x.mul(r.generator(r.variables[j]));
      // Linear in x and primitive over Q[y], since the constant coefficient is a unit.
      for (const c of [-1, 1])
        yield {
          g: product.add(r.constant(c)),
          proof: "primitive degree one over the other indeterminates",
        };
    }
  }
}
function latex(f: SparsePolynomial) {
  return (
    f.terms
      .map(
        ([v, c]) =>
          format(c) +
          v
            .map((e, i) =>
              e
                ? "\\mathit{" +
                  f.ring.variables[i].replaceAll("_", "\\_") +
                  "}^{" +
                  e +
                  "}"
                : "",
            )
            .join(""),
      )
      .join("+")
      .replaceAll("+-", "-") || "0"
  );
}
export async function sparseFactor(f: SparsePolynomial) {
  const r = f.ring;
  const factors: {
    factor: SparsePolynomial;
    multiplicity: number;
    proof: string;
  }[] = [];
  const original = f.terms[0]?.[1];
  if (!original)
    return checkSparseFactorization(
      f,
      [0n, 1n],
      [],
      { unit: "0", factors: [] },
      {
        id: "kernel",
        engine: "checked-cas",
        version: "0.1.0",
        command: "factor(" + JSON.stringify(f) + ")",
        representation: "sparse QQ coefficients",
      },
    );
  let rest = f.scale(rational(original[1], original[0]));
  const unit = r.constant(1);
  for (const { g, proof } of candidates(rest)) {
    if (rest.equals(unit)) break;
    let multiplicity = 0,
      q;
    while ((q = rest.quotient(g)) !== undefined) {
      multiplicity++;
      rest = q;
    }
    if (multiplicity) factors.push({ factor: g, multiplicity, proof });
  }
  // A residual scalar can arise when the chosen monomial order orients a candidate differently.
  let scalar = original;
  if (rest.terms.length === 1 && rest.terms[0][0].every((e) => e === 0)) {
    const [n, d] = rest.terms[0][1];
    scalar = rational(original[0] * n, original[1] * d);
    rest = unit;
  }
  const complete = rest.equals(unit);
  if (!complete) factors.push({ factor: rest, multiplicity: 1, proof: "open" });
  const raw = {
    unit: format(scalar),
    factors: factors.map((g) => ({
      factor: g.factor.toJSON(),
      multiplicity: g.multiplicity,
    })),
  };
  return checkSparseFactorization(f, scalar, factors, raw, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    command: "factor(" + JSON.stringify(f) + ")",
    representation: "sparse QQ coefficients",
  });
}

type Piece = { factor: SparsePolynomial; multiplicity: number };
// Verify a complete claim independently of the producer's proposed irreducibility labels.
export async function checkSparseFactorization(
  f: SparsePolynomial,
  scalar: Rational,
  pieces: Piece[],
  raw: unknown,
  receipt: Receipt,
) {
  const r = f.ring,
    remaining: string[] = [];
  let product = r.constant(format(scalar));
  const seen = new Set<string>();
  const factors = pieces.map(({ factor: g, multiplicity }, i) => {
    if (!Number.isSafeInteger(multiplicity) || multiplicity < 1)
      throw RangeError("Invalid factor multiplicity");
    product = product.mul(g.pow(multiplicity));
    const lead = g.terms[0]?.[1];
    if (!lead) throw RangeError("Zero factor");
    const monic = g.scale(rational(lead[1], lead[0]));
    const signature = JSON.stringify(monic);
    if (seen.has(signature)) remaining.push("group_associates." + i);
    seen.add(signature);
    const degree = Math.max(
      ...g.terms.map(([v]) => v.reduce((a, b) => a + b, 0)),
    );
    let proof = degree === 1 ? "degree one" : "open";
    if (degree > 1)
      for (const candidate of candidates(monic)) {
        const [a, b] = candidate.g.terms[0][1];
        if (monic.equals(candidate.g.scale(rational(b, a)))) {
          proof = candidate.proof;
          break;
        }
      }
    if (proof === "open") proof = modularIrreducibility(monic) ?? "open";
    if (proof === "open") remaining.push("irreducibility." + i);
    return { factor: g.toJSON(), multiplicity, proof };
  });
  const value = { unit: format(scalar), factors };
  const diff = f.sub(product);
  let verdict: Verdict;
  if (diff.terms.length)
    verdict = {
      status: "refuted",
      reason: "The proposed product differs at an exact rational point",
      point: nonzeroPoint(diff),
      artifact: diff.toJSON(),
    };
  else if (!f.terms.length || remaining.length)
    verdict = {
      status: "unchecked",
      reason: "The product reconstructs the input. Completeness remains open.",
      open: remaining.length ? remaining : ["nonzero_input"],
    };
  else
    verdict = {
      status: "proven",
      reason:
        "Exact product and irreducibility verified over the stated rational polynomial ring",
      artifact: value,
    };
  const source = { syntax: "sparse-QQ-json", text: JSON.stringify(f) };
  const base = "http://www.openmath.org/cd";
  const dictionaries = [
    {
      base,
      cd: "set1",
      sha256:
        "6d4995d2e7f1f24e062f52f600f33cceabe24e3055927e668dbea6a5dd0c5ea2",
    },
    {
      base,
      cd: "setname1",
      sha256:
        "746cc460c6aec8601d72dbfe16b99451dcd24f165b2d9ec4f77b4f391bd54abd",
    },
  ];
  const variables = r.variables.map<Json>((name) => ({
    name,
    membership: {
      kind: "OMA",
      applicant: { kind: "OMS", cd: "set1", name: "in" },
      arguments: [
        { kind: "OMV", name },
        { kind: "OMS", cd: "setname1", name: "Q" },
      ] satisfies [Json, Json],
    },
  }));
  const trace = await makeTrace(
    { latex: latex(f), source },
    {
      latex:
        format(scalar) +
        pieces
          .map(
            (g) =>
              "\\left(" + latex(g.factor) + "\\right)^{" + g.multiplicity + "}",
          )
          .join(""),
      source: {
        syntax: "sparse-factorization-json",
        text: JSON.stringify(value),
      },
    },
    raw,
    receipt,
    "factor",
    "complete_irreducible_factorization",
    verdict,
    "sparse product and irreducible factor identification",
    variables,
    dictionaries,
  );
  return { value, trace };
}
