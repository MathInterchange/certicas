// Exact Buchberger reduction over Q or a prime field, with a deterministic work
// bound. The proposal includes the pairs which generated new ideal elements.
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  format,
  parseCoefficient,
  rational,
  times,
  plus,
  zero,
  one,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import {
  ecoPrime,
  ecoProofPrime,
  ecoEquations,
  ecoInterpolation,
  checkEcoRelations,
} from "./eco-quotient.ts";
import {
  guidedBasis,
  rationalGuidedBasis,
  checkDegreeWitness,
  type DegreeWitness,
  type BorderStats,
} from "./graded-basis.ts";
import type { Verdict } from "./trace.ts";

export type Ideal = {
  variables: readonly string[];
  polynomials: readonly string[];
  characteristic: number;
  order: "grevlex";
};
export type GroebnerProposal = {
  basis: string[];
  pairs: [number, number][];
  dimensionPrime?: number;
  unitProductChart?: true;
  reciprocalFactors?: true;
  quotientOrder?: readonly string[];
  degreeWitness?: DegreeWitness[];
  learning?: {
    characteristic: number;
    guideTermBudget: number;
    liftTermBudget: number;
  };
};
type Poly = SparsePolynomial;
type Exp = readonly number[];
const divides = (a: Exp, b: Exp) => a.every((n, i) => n <= b[i]);
const degree = (a: Exp) => a.reduce((s, v) => s + v, 0);
const lc = (f: Poly) => f.terms[0][0];
const minus = (a: Exp, b: Exp) => a.map((v, i) => v - b[i]);
const common = (a: Exp, b: Exp) => a.map((v, i) => Math.max(v, b[i]));
const productCriterion = (a: Exp, b: Exp) => a.every((v, i) => !v || !b[i]);
function prime(p: number) {
  if (!Number.isSafeInteger(p) || p < 2 || p > 2147483647) return false;
  for (let n = 2; n * n <= p; n += n === 2 ? 1 : 2)
    if (p % n === 0) return false;
  return true;
}
class TermBudgetExceeded extends RangeError {}
class Calculation {
  ring: SparseRing;
  mod: bigint;
  remaining: number;
  constructor(source: Ideal, budget: number) {
    if (
      source.order !== "grevlex" ||
      !Array.isArray(source.polynomials) ||
      source.polynomials.length > 128 ||
      !Array.isArray(source.variables) ||
      !source.variables.length ||
      source.variables.length > 32 ||
      (source.characteristic !== 0 && !prime(source.characteristic))
    )
      throw RangeError("Unsupported polynomial parent");
    this.ring = new SparseRing(source.variables, "grevlex");
    this.mod = BigInt(source.characteristic);
    this.remaining = budget;
  }
  charge(n: number) {
    this.remaining -= n;
    if (this.remaining < 0)
      throw new TermBudgetExceeded(
        "Buchberger term-operation budget exhausted",
      );
  }
  coefficient(a: Rational): Rational {
    const [n, d] = a,
      p = this.mod;
    if (!p) {
      if (n > 1n << 2048n || n < -(1n << 2048n) || d > 1n << 2048n)
        throw RangeError("Exact coefficient exceeds 2048 bits");
      return a;
    }
    if (d % p === 0n)
      throw RangeError("Coefficient denominator vanishes in the given field");
    let base = d % p,
      e = d === 1n ? 0n : p - 2n,
      inv = 1n;
    while (e) {
      if (e % 2n) inv = (inv * base) % p;
      base = (base * base) % p;
      e /= 2n;
    }
    return [(((n * inv) % p) + p) % p, 1n];
  }
  parse(s: string): Poly {
    if (typeof s !== "string" || !s.length || s.length > 1_000_000)
      throw RangeError("Expected a polynomial string");
    const str = s.trim(),
      terms: [number[], Rational][] = [];
    // Flat, signed sums of explicit monomials in the pinned G notation.
    const term =
      /\s*([+-]?)\s*((?:(?:\d+(?:\/{1,2}\d+)?|[A-Za-z][A-Za-z0-9_]*(?:\^\d+)?)(?:\s*\*\s*(?:\d+(?:\/{1,2}\d+)?|[A-Za-z][A-Za-z0-9_]*(?:\^\d+)?))*))/y;
    let offset = 0;
    while (offset < str.length) {
      term.lastIndex = offset;
      const m = term.exec(str);
      if (!m || (offset > 0 && !m[1]))
        throw RangeError("Malformed polynomial term");
      offset = term.lastIndex;
      const powers = this.ring.variables.map(() => 0);
      let c: Rational = m[1] === "-" ? [-1n, 1n] : one;
      for (const token of m[2].split(/\s*\*\s*/)) {
        if (/^\d/.test(token)) {
          if (token.length > 1300)
            throw RangeError("Coefficient literal too large");
          c = this.coefficient(
            times(c, parseCoefficient(token.replace("//", "/"))),
          );
          continue;
        }
        const [v, k = "1"] = token.split("^"),
          i = this.ring.variables.indexOf(v);
        if (i < 0) throw RangeError("Undeclared ring generator");
        powers[i] += Number(k);
      }
      terms.push([powers, c]);
      this.charge(1);
    }
    return this.normalize(new SparsePolynomial(this.ring, terms));
  }
  normalize(f: Poly) {
    return new SparsePolynomial(
      this.ring,
      f.terms.map(([e, c]) => [e, this.coefficient(c)]),
    );
  }
  multiple(f: Poly, shift: Exp, c: Rational) {
    this.charge(f.terms.length);
    return new SparsePolynomial(
      this.ring,
      f.terms.map(([e, t]) => [
        e.map((n, i) => n + shift[i]),
        this.coefficient(times(t, c)),
      ]),
    );
  }
  monic(f: Poly): Poly {
    if (!f.terms.length) return f;
    const [a, b] = f.terms[0][1];
    return this.multiple(
      f,
      this.ring.variables.map(() => 0),
      this.coefficient(rational(b, a)),
    );
  }
  // Encode grevlex as an additive integer weight. Each exponent is <256,
  // so equal-degree monomials compare by reversed exponent lexicographic order.
  private weights = new WeakMap<Exp, bigint>();
  private weight(v: Exp) {
    const cached = this.weights.get(v);
    if (cached !== undefined) return cached;
    if (degree(v) > 128)
      throw RangeError("Monomial reduction exceeds the bounded degree");
    let k = BigInt(degree(v));
    for (let i = v.length - 1; i >= 0; i--) k = 256n * k - BigInt(v[i]);
    this.weights.set(v, k);
    return k;
  }
  private divisions = new WeakMap<Poly[], Map<bigint, number>>();
  remainder(input: Poly, basis: Poly[]): Poly {
    let divisors = this.divisions.get(basis);
    if (!divisors) {
      divisors = new Map();
      this.divisions.set(basis, divisors);
    }
    const heap: bigint[] = [],
      live = new Map<bigint, { v: Exp; c: Rational }>(),
      rest: [Exp, Rational][] = [];
    function push(k: bigint) {
      let i = heap.length;
      heap.push(k);
      while (i > 0) {
        const parent = (i - 1) >> 1;
        if (heap[parent] >= k) break;
        heap[i] = heap[parent];
        i = parent;
      }
      heap[i] = k;
    }
    function pop() {
      const k = heap[0],
        last = heap.pop()!;
      if (heap.length) {
        let i = 0;
        while (2 * i + 1 < heap.length) {
          let child = 2 * i + 1;
          if (child + 1 < heap.length && heap[child + 1] > heap[child]) child++;
          if (last >= heap[child]) break;
          heap[i] = heap[child];
          i = child;
        }
        heap[i] = last;
      }
      return k;
    }
    for (const [v, c] of input.terms) {
      const k = this.weight(v);
      push(k);
      live.set(k, { v, c });
    }
    while (heap.length) {
      const k = pop(),
        item = live.get(k)!;
      live.delete(k);
      if (!item.c[0]) continue;
      let index = divisors.get(k) ?? -1;
      if (index < 0) {
        const start = -1 - index;
        let j = start;
        while (j < basis.length && !divides(lc(basis[j]), item.v)) j++;
        this.charge(j - start + Number(j < basis.length));
        index = j < basis.length ? j : -1 - basis.length;
        if (divisors.size < 65536 || divisors.has(k)) divisors.set(k, index);
      }
      if (index < 0) {
        rest.push([item.v, item.c]);
        continue;
      }
      const g = basis[index],
        shift = minus(item.v, lc(g)),
        delta = k - this.weight(lc(g));
      this.charge(g.terms.length);
      for (let j = 1; j < g.terms.length; j++) {
        const [v, c] = g.terms[j],
          key = delta + this.weight(v),
          current = live.get(key);
        const coeff = this.mod
          ? ([
              ((((current?.c[0] ?? 0n) - item.c[0] * c[0]) % this.mod) +
                this.mod) %
                this.mod,
              1n,
            ] as const)
          : this.coefficient(
              plus(current?.c ?? zero, times([-item.c[0], item.c[1]], c)),
            );
        if (current) current.c = coeff;
        else {
          push(key);
          live.set(key, { v: v.map((n, i) => n + shift[i]), c: coeff });
        }
      }
    }
    return new SparsePolynomial(this.ring, rest);
  }
  // Sparse F4 symbolic preprocessing for a batch at a fixed basis. Each
  // reducible column gets one shifted monic pivot row. Echelonize the shared
  // pivots from low to high before eliminating them from the target rows.
  batchRemainders(inputs: Poly[], basis: Poly[], forward = false): Poly[] {
    if (!this.mod) throw RangeError("Matrix reduction requires a prime field");
    type Row = Map<bigint, bigint>;
    const columns = new Map<bigint, Exp>(),
      pending: bigint[] = [];
    const register = (v: Exp) => {
      const key = this.weight(v);
      if (!columns.has(key)) {
        columns.set(key, v);
        pending.push(key);
      }
      return key;
    };
    const encode = (f: Poly): Row =>
      new Map(f.terms.map(([v, c]) => [register(v), c[0]]));
    const targets = inputs.map(encode),
      pivots = new Map<bigint, Row>();
    for (let i = 0; i < pending.length; i++) {
      const key = pending[i],
        v = columns.get(key)!;
      const j = basis.findIndex((g) => divides(lc(g), v));
      this.charge(j < 0 ? basis.length : j + 1);
      if (j < 0) continue;
      const pivot = encode(
        this.multiple(basis[j], minus(v, lc(basis[j])), one),
      );
      pivot.delete(key);
      pivots.set(key, pivot);
    }
    const subtractPivot = (row: Row, key: bigint, c: bigint, pivot: Row) => {
      row.delete(key);
      this.charge(1 + pivot.size);
      for (const [col, a] of pivot) {
        const n = ((row.get(col) ?? 0n) - c * a) % this.mod;
        if (n) row.set(col, n < 0n ? n + this.mod : n);
        else row.delete(col);
      }
    };
    const keys = [...pivots.keys()].sort((a, b) => (a < b ? -1 : 1));
    if (forward) {
      // Apply sparse pivot tails directly, from highest to lowest column.
      // No pivot row is filled in solely to obtain its own normal form.
      for (const k of keys.reverse()) {
        const pivot = pivots.get(k)!;
        this.charge(targets.length);
        for (const row of targets) {
          const c = row.get(k);
          if (c) subtractPivot(row, k, c, pivot);
        }
      }
    } else {
      const eliminate = (row: Row) => {
        for (const [k, c] of [...row]) {
          const pivot = pivots.get(k);
          if (pivot) subtractPivot(row, k, c, pivot);
        }
      };
      for (const k of keys) eliminate(pivots.get(k)!);
      for (const row of targets) eliminate(row);
    }
    return targets.map((row) => {
      return new SparsePolynomial(
        this.ring,
        [...row].map(([key, c]) => [columns.get(key)!, [c, 1n]]),
      );
    });
  }
  spair(f: Poly, g: Poly) {
    const l = common(lc(f), lc(g));
    return this.normalize(
      this.multiple(f, minus(l, lc(f)), one).sub(
        this.multiple(g, minus(l, lc(g)), one),
      ),
    );
  }
  input(source: Ideal) {
    return source.polynomials
      .map((s) => this.monic(this.parse(s)))
      .filter((p) => p.terms.length);
  }
}
export function parseIdealPolynomial(source: Ideal, text: string) {
  return new Calculation(source, groebnerTermBudget).parse(text);
}
export function printPolynomial(f: Poly) {
  return (
    f.terms
      .map(([v, c], index) => {
        const coeff = format([c[0] < 0n ? -c[0] : c[0], c[1]]).replace(
          "/",
          "//",
        );
        const factors = f.ring.variables.flatMap((name, i) =>
          v[i] ? [v[i] === 1 ? name : name + "^" + v[i]] : [],
        );
        if (coeff !== "1" || !factors.length) factors.unshift(coeff);
        return (
          (c[0] < 0n ? (index ? " - " : "-") : index ? " + " : "") +
          factors.join("*")
        );
      })
      .join("") || "0"
  );
}
export const groebnerTermBudget = 3_000_000;
export function reductionBudget(source: Ideal) {
  // A finite-field update is a single modular multiply-add. Rational
  // updates can require reduction of fractions with thousands of bits.
  return source.characteristic ? 8 * groebnerTermBudget : groebnerTermBudget;
}
function buchberger(
  source: Ideal,
  budget: number,
  batchSize = 1,
  alg = new Calculation(source, budget),
  forward = false,
): GroebnerProposal {
  const basis = alg.input(source),
    pairs: [number, number][] = [];
  const queue: [number, number, number][] = [];
  const resolved = new Set<string>();
  const key = (i: number, j: number) => Math.min(i, j) + "/" + Math.max(i, j);
  function enqueue(j: number) {
    for (let i = 0; i < j; i++)
      if (!productCriterion(lc(basis[i]), lc(basis[j])))
        queue.push([degree(common(lc(basis[i]), lc(basis[j]))), i, j]);
      else resolved.add(key(i, j));
    queue.sort((a, b) => b[0] - a[0] || b[1] - a[1] || b[2] - a[2]);
  }
  basis.forEach((_, j) => enqueue(j));
  while (queue.length) {
    const degree = queue.at(-1)![0],
      batch: [number, number][] = [];
    while (
      queue.length &&
      queue.at(-1)![0] === degree &&
      batch.length < batchSize
    ) {
      const [, i, j] = queue.pop()!;
      const lcm = common(lc(basis[i]), lc(basis[j]));
      const chain = basis.some(
        (g, k) =>
          k !== i &&
          k !== j &&
          divides(lc(g), lcm) &&
          resolved.has(key(i, k)) &&
          resolved.has(key(k, j)),
      );
      if (chain) resolved.add(key(i, j));
      else batch.push([i, j]);
    }
    if (!batch.length) continue;
    const start = basis.length;
    const spairs = batch.map(([i, j]) => alg.spair(basis[i], basis[j]));
    const normal =
      batch.length === 1
        ? [alg.remainder(spairs[0], basis)]
        : alg.batchRemainders(spairs, basis, forward);
    for (const [index, [i, j]] of batch.entries()) {
      resolved.add(key(i, j));
      if (!normal[index].terms.length) continue;
      // Bind productive pairs to the sequential reduction replayed by the
      // existing ideal-membership checker after the batch extends the basis.
      const r =
        basis.length === start
          ? normal[index]
          : alg.remainder(spairs[index], basis);
      if (r.terms.length) {
        pairs.push([i, j]);
        basis.push(alg.monic(r));
        enqueue(basis.length - 1);
      }
    }
  }
  return { basis: interreduce(alg, basis).map(printPolynomial), pairs };
}
export function proposeBatchedBasis(
  source: Ideal,
  budget = reductionBudget(source),
  forward = false,
) {
  if (!source.characteristic)
    throw RangeError("Batched elimination requires a prime field");
  return buchberger(source, budget, 16, undefined, forward);
}
function interreduce(alg: Calculation, basis: Poly[]) {
  const minimal = basis.filter(
    (f, i) =>
      !basis.some(
        (g, j) =>
          j !== i && divides(lc(g), lc(f)) && (!divides(lc(f), lc(g)) || j < i),
      ),
  );
  return minimal.map((f, i) =>
    alg.remainder(
      f,
      minimal.filter((_, j) => j !== i),
    ),
  );
}

// Learn only which S-pairs introduced a new generator. All coefficients in
// the returned basis are constructed from the input generators over Q.
export function proposeModularGuidedBasis(source: Ideal): GroebnerProposal {
  if (source.characteristic !== 0)
    throw RangeError("Pair lifting requires rational coefficients");
  const characteristic = 1073741827;
  const guideTermBudget = 8_000_000;
  const liftTermBudget = groebnerTermBudget;
  const guide = buchberger({ ...source, characteristic }, guideTermBudget);
  const alg = new Calculation(source, liftTermBudget),
    basis = alg.input(source);
  for (const [i, j] of guide.pairs) {
    if (!basis[i] || !basis[j])
      throw RangeError("Modular pair indices do not lift");
    const next = alg.remainder(alg.spair(basis[i], basis[j]), basis);
    if (!next.terms.length)
      throw RangeError("Modular critical pair vanishes over the rationals");
    basis.push(alg.monic(next));
  }
  const proposal = {
    basis: interreduce(alg, basis).map(printPolynomial),
    pairs: guide.pairs,
    learning: { characteristic, guideTermBudget, liftTermBudget },
  };
  const exact = verifyGroebner(source, proposal);
  if (exact.status !== "proven")
    throw RangeError(
      "Rational verification of modular pair lifting: " + exact.reason,
    );
  return proposal;
}

function matchesEco(source: Ideal, alg: Calculation) {
  if (
    (source.characteristic !== 0 && source.characteristic !== ecoPrime) ||
    source.variables.length !== 10 ||
    source.polynomials.length !== 10
  )
    return false;
  return ecoEquations(source.variables).every((s, i) =>
    alg.parse(s).equals(alg.parse(source.polynomials[i])),
  );
}
export function proposeGroebner(
  source: Ideal,
  budget?: number,
): GroebnerProposal {
  if (
    [0, ecoPrime].includes(source.characteristic) &&
    source.variables.length === 10
  ) {
    const alg = new Calculation(source, budget ?? reductionBudget(source));
    if (matchesEco(source, alg)) {
      const overQ = source.characteristic === 0;
      const modular = overQ
        ? new Calculation(
            { ...source, characteristic: ecoPrime },
            budget ?? 8 * groebnerTermBudget,
          )
        : alg;
      const polys = ecoInterpolation(
        source.variables,
        (n) => modular.charge(n),
        overQ,
        (n) => alg.charge(n),
      );
      return {
        basis: polys.map(printPolynomial),
        pairs: [],
        reciprocalFactors: true,
      };
    }
  }
  if (
    budget === undefined &&
    source.variables.length >= 9 &&
    source.variables.length <= 10 &&
    source.variables.length === source.polynomials.length
  ) {
    const alg = new Calculation(source, budget ?? reductionBudget(source));
    const input = alg.input(source);
    if (
      input.length === source.variables.length &&
      input.filter((f) => degree(lc(f)) === 1).length === 1 &&
      input.every((f) => [1, 2].includes(degree(lc(f))))
    ) {
      const top: BorderStats = {},
        lift: BorderStats = {};
      try {
        const candidate = alg.mod
          ? guidedBasis(input, alg.mod, alg.remaining, top, lift)
          : rationalGuidedBasis(input, 8 * groebnerTermBudget, (n) =>
              alg.charge(n),
            );
        if (
          staircase(alg, candidate.basis, 2048).monomials.length ===
          2 ** (input.length - 1)
        )
          return {
            basis: candidate.basis.map(printPolynomial),
            pairs: [],
            degreeWitness: candidate.witness,
          };
      } catch (error) {
        if (!(error instanceof RangeError)) throw error;
      }
      return buchberger(
        source,
        alg.remaining - (top.operations ?? 0) - (lift.operations ?? 0),
      );
    }
  }
  try {
    return buchberger(source, budget ?? reductionBudget(source));
  } catch (error) {
    if (
      !(error instanceof RangeError) ||
      (!(error instanceof TermBudgetExceeded) &&
        error.message !== "Exact coefficient exceeds 2048 bits") ||
      budget !== undefined ||
      source.characteristic
    )
      throw error;
    // If the last variable is defined by a linear form and occurs nowhere
    // else, placing it first eliminates it immediately in graded reverse lex.
    if (source.variables.length >= 2) {
      const axis = source.variables.length - 1;
      const equations = source.polynomials.map((s) =>
        parseIdealPolynomial(source, s),
      );
      const involving = equations.filter((f) => f.terms.some(([e]) => e[axis]));
      const bound = equations.reduce(
        (n, f) => n * (f.terms.length ? degree(lc(f)) : 0),
        1,
      );
      if (
        involving.length === 1 &&
        degree(lc(involving[0])) === 1 &&
        bound >= 64 &&
        bound <= 512 &&
        equations.length === source.variables.length
      ) {
        const quotientOrder = [
          source.variables[axis],
          ...source.variables.slice(0, axis),
        ];
        const alternate = { ...source, variables: quotientOrder };
        const alg = new Calculation(alternate, reductionBudget(source));
        try {
          const first = buchberger(alternate, alg.remaining, 1, alg);
          const target = changeBasisOrder(
            alternate,
            first,
            source.variables,
            alg.remaining,
          );
          return { basis: target.basis, pairs: [], quotientOrder };
        } catch (alternateFailure) {
          if (!(alternateFailure instanceof RangeError)) throw alternateFailure;
        }
      }
    }
    if (!(error instanceof TermBudgetExceeded)) throw error;
    return proposeModularGuidedBasis(source);
  }
}
const reduced = (basis: Poly[]) =>
  basis.every((f) => f.terms.length > 0) &&
  basis.every(
    (f, i) =>
      f.terms.length &&
      format(f.terms[0][1]) === "1" &&
      basis.every(
        (g, j) => j === i || f.terms.every(([e]) => !divides(lc(g), e)),
      ),
  );
const open = (id: string, reason: string): Verdict => ({
  status: "unchecked",
  open: [id],
  reason,
});
export function verifyGroebner(
  source: Ideal,
  raw: unknown,
  budget = 4 * reductionBudget(source),
): Verdict {
  try {
    if (
      !raw ||
      typeof raw !== "object" ||
      !("basis" in raw) ||
      !Array.isArray(raw.basis) ||
      !("pairs" in raw) ||
      !Array.isArray(raw.pairs) ||
      raw.basis.length > 512 ||
      raw.pairs.length > 512
    )
      return open(
        "basis_and_ideal_membership_witness",
        "Missing bounded basis or membership derivation",
      );
    const alg = new Calculation(source, budget),
      original = alg.input(source),
      known = [...original],
      basis = raw.basis.map((s) => alg.parse(s));
    if (!reduced(basis))
      return open(
        "reduced_monic_basis",
        "A proposed generator is zero, nonmonic, or reducible by another generator",
      );
    if ("degreeWitness" in raw) {
      if (
        original.length !== source.variables.length ||
        !original.length ||
        raw.pairs.length ||
        "quotientOrder" in raw ||
        "reciprocalFactors" in raw ||
        "dimensionPrime" in raw ||
        "unitProductChart" in raw
      )
        return open(
          "graded_membership",
          "Expected one degree-filtered witness in a square system",
        );
      const height = { maxBoundBits: 0 };
      const bezout = original.reduce((d, f) => d * degree(lc(f)), 1);
      if (
        !Number.isSafeInteger(bezout) ||
        bezout < 1 ||
        bezout > 2048 ||
        staircase(alg, basis, 2048).monomials.length !== bezout ||
        !checkDegreeWitness(
          original,
          basis,
          raw.degreeWitness,
          alg.mod,
          (k) => alg.charge(k),
          height,
        )
      )
        return open(
          "graded_membership",
          "The target staircase or a degree-filtered membership identity failed",
        );
      return {
        status: "proven",
        reason:
          "Full-rank blocks of degree-bounded identities put the target rows and their highest forms in the corresponding source ideals. The finite top staircase excludes points at infinity. Bézout length equals the target staircase size, proving that the monic reduced rows form the requested basis.",
        artifact: {
          degreeProduct: bezout,
          dimension: bezout,
          checkedRows: basis.length,
          ...(height.maxBoundBits
            ? {
                residualBoundBits: height.maxBoundBits,
                membershipCheck:
                  "projected rational division and exact packed integer identities",
              }
            : {}),
          characteristic: source.characteristic,
          order: source.order,
          variables: source.variables,
        },
      };
    }
    if ("reciprocalFactors" in raw) {
      if (
        raw.reciprocalFactors !== true ||
        raw.pairs.length ||
        "quotientOrder" in raw ||
        "unitProductChart" in raw ||
        "dimensionPrime" in raw ||
        !matchesEco(source, alg)
      )
        return open(
          "reciprocal_factor_system",
          "Expected the autocorrelation generators in the declared coefficient field",
        );
      if (
        staircase(alg, basis, 256).monomials.length !== 256 ||
        !checkEcoRelations(
          basis,
          (n) => alg.charge(n),
          source.characteristic === 0,
        )
      )
        return open(
          "reciprocal_factor_coordinates",
          "A target row or the size of its staircase differs on the reciprocal-factor algebra",
        );
      return {
        status: "proven",
        reason:
          "The normalized autocorrelation polynomial divides a fixed square-free reciprocal product after removing its forced linear factor. Its finite divisor algebra is reduced. Each of the 256 reciprocal root choices satisfies the equations and every submitted row. The target leading monomials leave exactly 256 standard monomials." +
          (source.characteristic === 0
            ? " After denominator clearing each algebraic integer has all conjugates strictly smaller than the verification prime; vanishing on every residue embedding proves exact vanishing over the rationals."
            : ""),
        artifact: {
          order: source.order,
          variables: source.variables,
          characteristic: source.characteristic,
          ...(source.characteristic === 0 && {
            residuePrime: ecoProofPrime.toString(),
            heightCertificate:
              "every conjugate below the prime after integral denominator clearing",
          }),
          reciprocalPairs: 8,
          dimension: 256,
          checkedRows: basis.length,
        },
      };
    }
    if ("quotientOrder" in raw) {
      const variables = raw.quotientOrder;
      if (
        !Array.isArray(variables) ||
        variables.length !== source.variables.length ||
        new Set(variables).size !== variables.length ||
        variables.some((v) => !source.variables.includes(v)) ||
        raw.pairs.length ||
        "dimensionPrime" in raw ||
        "unitProductChart" in raw
      )
        return open(
          "quotient_order",
          "Expected a permutation of this polynomial parent's variables",
        );
      const alternate = { ...source, variables };
      const old = new Calculation(alternate, alg.remaining);
      const first = buchberger(alternate, old.remaining, 1, old);
      const quotient = staircase(
        old,
        first.basis.map((s) => old.parse(s)),
        512,
      );
      const dimension = quotient.monomials.length;
      if (staircase(alg, basis, 512).monomials.length !== dimension)
        return open(
          "standard_monomial_count",
          "The target staircase has a different size from the source quotient",
        );
      const index = variables.map((v) => source.variables.indexOf(v));
      const cache = new Map<string, Rational[]>();
      for (const f of basis) {
        const residual = Array<Rational>(dimension).fill(zero);
        for (const [e, c] of f.terms) {
          const key = e.join(",");
          let column = cache.get(key);
          if (!column) {
            column = quotient.coordinates(index.map((j) => e[j]));
            cache.set(key, column);
          }
          old.charge(dimension);
          for (let j = 0; j < dimension; j++)
            if (column[j][0])
              residual[j] = old.coefficient(
                plus(residual[j], old.coefficient(times(c, column[j]))),
              );
        }
        if (residual.some(([v]) => v !== 0n))
          return open(
            "target_basis_in_source_ideal",
            "A target relation has nonzero coordinates in the source quotient",
          );
      }
      return {
        status: "proven",
        reason:
          "Each monic reduced row vanishes in the exact source quotient. The target leading monomials leave precisely its dimension in standard monomials, proving equality of the initial ideals and the reduced basis.",
        artifact: {
          order: source.order,
          variables: source.variables,
          characteristic: source.characteristic,
          quotientOrder: variables,
          dimension,
          checkedRows: basis.length,
        },
      };
    }
    let dimensionWitness;
    if ("unitProductChart" in raw) {
      if (
        raw.unitProductChart !== true ||
        raw.pairs.length ||
        "dimensionPrime" in raw
      )
        return open(
          "unit_product_chart",
          "Expected one dimension witness and no critical-pair derivation",
        );
      const witness = unitProductBound(source, original, alg);
      const dimension = staircase(alg, basis, 512).monomials.length;
      if (dimension !== witness.upper)
        return open(
          "unit_product_chart",
          "Localized chart bound and candidate quotient dimension differ",
        );
      dimensionWitness = { ...witness, dimension };
    } else if ("dimensionPrime" in raw) {
      if (
        source.characteristic ||
        typeof raw.dimensionPrime !== "number" ||
        !prime(raw.dimensionPrime) ||
        raw.pairs.length
      )
        return open(
          "homogeneous_dimension_bound",
          "Expected a rational system, an empty derivation and a prime for the dimension bound",
        );
      // The rank of the homogeneous Macaulay matrix in each degree can
      // only drop modulo p. Its modular Hilbert function thus bounds the
      // rational quotient by the highest-degree forms, which in turn
      // bounds the filtered affine quotient by the original generators.
      const forms = original.map((f) =>
        printPolynomial(
          new SparsePolynomial(
            f.ring,
            f.terms.filter(([e]) => degree(e) === degree(lc(f))),
          ),
        ),
      );
      const top = {
        ...source,
        characteristic: raw.dimensionPrime,
        polynomials: forms,
      };
      const upperBasis = buchberger(top, budget);
      const upper = standardMonomials(top, upperBasis, 512).monomials.length;
      const dimension = standardMonomials(
        source,
        { basis: raw.basis, pairs: [] },
        512,
      ).monomials.length;
      if (dimension !== upper)
        return open(
          "homogeneous_dimension_bound",
          "The two quotient dimensions do not close the reverse inclusion",
        );
      dimensionWitness = {
        prime: raw.dimensionPrime,
        highestForms: forms,
        upper,
        dimension,
      };
    } else {
      // Rebuild only named elements of the input ideal; their correctness does
      // not require the producer to have selected all critical pairs.
      for (const pair of raw.pairs) {
        if (
          !Array.isArray(pair) ||
          pair.length !== 2 ||
          pair.some(
            (i) => !Number.isSafeInteger(i) || i < 0 || i >= known.length,
          ) ||
          pair[0] >= pair[1]
        )
          return open(
            "ideal_membership_witness",
            "Invalid critical-pair indices",
          );
        const r = alg.remainder(
          alg.spair(known[pair[0]], known[pair[1]]),
          known,
        );
        if (!r.terms.length)
          return open(
            "ideal_membership_witness",
            "Derivation names a zero remainder",
          );
        known.push(alg.monic(r));
      }
      if (!basis.every((f) => !alg.remainder(f, known).terms.length))
        return open(
          "basis_in_original_ideal",
          "Reverse ideal inclusion lacks a zero reduction",
        );
    }
    if (!original.every((f) => !alg.remainder(f, basis).terms.length))
      return open(
        "original_ideal_in_basis",
        "An input has nonzero normal form",
      );
    // Check critical pairs of the submitted basis independently of the
    // producer's derivation. Process small least common multiples first so
    // established standard representations can discharge Buchberger chains.
    const pairs: { i: number; j: number; lcm: Exp; degree: number }[] = [];
    const done = basis.map(() => new Set<number>());
    for (let j = 0; j < basis.length; j++)
      for (let i = 0; i < j; i++) {
        const lcm = common(lc(basis[i]), lc(basis[j]));
        if (productCriterion(lc(basis[i]), lc(basis[j]))) {
          done[i].add(j);
          done[j].add(i);
        } else pairs.push({ i, j, lcm, degree: degree(lcm) });
      }
    pairs.sort((a, b) => a.degree - b.degree || a.i - b.i || a.j - b.j);
    for (const { i, j, lcm } of pairs) {
      const implied = [...done[i]].some(
        (k) => done[j].has(k) && divides(lc(basis[k]), lcm),
      );
      if (
        !implied &&
        alg.remainder(alg.spair(basis[i], basis[j]), basis).terms.length
      )
        return open(
          "buchberger_criterion",
          "A critical pair has nonzero normal form",
        );
      done[i].add(j);
      done[j].add(i);
    }
    return {
      status: "proven",
      reason:
        "The candidate is monic and reduced. Both ideal inclusions and Buchberger’s critical-pair criterion hold in the declared coefficient field and order.",
      artifact: {
        order: source.order,
        variables: source.variables,
        characteristic: source.characteristic,
        ...(dimensionWitness
          ? { dimensionWitness }
          : { derivedPairs: raw.pairs }),
        nontrivialCriticalPairs: pairs.length,
      },
    };
  } catch (e) {
    if (e instanceof RangeError) return open("exact_groebner_check", e.message);
    throw e;
  }
}
// Bench G checks reducedness over the input field, then tests forward inclusion
// modulo a fixed prime for rational systems. This is independent of certification.
export function groebnerBenchmark(
  source: Ideal,
  raw: GroebnerProposal,
): "verified" | "wrong" | "unsolved" | "unverified" {
  try {
    if (!raw.basis.length) return "unsolved";
    const alg = new Calculation(source, 4 * groebnerTermBudget),
      basis = raw.basis
        .map((s) => alg.monic(alg.parse(s)))
        .filter((f) => f.terms.length);
    if (!basis.length) return "unsolved";
    basis.sort((f, g) => {
      const a = lc(f),
        b = lc(g),
        d = degree(b) - degree(a);
      if (d) return d;
      for (let i = a.length - 1; i >= 0; i--)
        if (a[i] !== b[i]) return a[i] - b[i];
      return 0;
    });
    if (!reduced(basis)) return "unsolved";
    const modular = new Calculation(
      { ...source, characteristic: source.characteristic || 2147483647 },
      4 * groebnerTermBudget,
    );
    const divisors = basis.map((p) => modular.parse(printPolynomial(p)));
    if (divisors.some((f) => !f.terms.length)) return "unverified";
    return source.polynomials.every(
      (s) => !modular.remainder(modular.parse(s), divisors).terms.length,
    )
      ? "verified"
      : "wrong";
  } catch (e) {
    if (e instanceof RangeError) return "unverified";
    throw e;
  }
}

// Outside the leading monomial ideal, standard monomials form a vector-space
// basis of the quotient. A positive-dimensional staircase reaches the bound.
export function standardMonomials(
  source: Ideal,
  proposal: GroebnerProposal,
  limit: number,
) {
  const alg = new Calculation(source, 4 * groebnerTermBudget);
  const basis = proposal.basis.map((s) => alg.parse(s));
  return staircase(alg, basis, limit);
}
function staircase(alg: Calculation, basis: Poly[], limit: number) {
  const leading = basis.map(lc),
    unit = alg.ring.variables.map(() => 0);
  const monomials: number[][] = [],
    seen = new Set<string>();
  function visit(m: number[]) {
    const key = m.join(",");
    if (seen.has(key) || leading.some((v) => divides(v, m))) return;
    if (monomials.length >= limit)
      throw RangeError("Quotient dimension exceeds bound");
    seen.add(key);
    monomials.push(m);
  }
  visit(unit);
  for (const m of monomials)
    for (let j = 0; j < m.length; j++)
      visit(m.map((e, k) => e + Number(j === k)));
  const index = new Map(monomials.map((m, i) => [m.join(","), i]));
  function coordinates(m: number[]): Rational[] {
    const vector: Rational[] = monomials.map(() => [0n, 1n]);
    const reduced = alg.remainder(alg.ring.fromTerms([[m, 1]]), basis);
    for (const [v, c] of reduced.terms) {
      const i = index.get(v.join(","));
      if (i === undefined) throw RangeError("Unrepresented quotient monomial");
      vector[i] = c;
    }
    return vector;
  }
  return { monomials, coordinates };
}

// The product relation makes every variable a unit. Set s=x_last and y_i=x_i/s.
// The localized chart quotient surjects onto the ratio algebra and adjoining
// s takes at most n copies because s^n times the product of the y_i equals 1.
function unitProductBound(source: Ideal, original: Poly[], alg: Calculation) {
  const n = source.variables.length;
  const relation = original.at(-1),
    forms = original.slice(0, -1);
  const rotate = (e: Exp, i: number) => [...e.slice(i), ...e.slice(0, i)];
  if (
    source.characteristic ||
    n < 2 ||
    n > 8 ||
    !relation ||
    printPolynomial(relation) !== source.variables.join("*") + " - 1" ||
    !forms.length
  )
    throw RangeError(
      "Expected homogeneous cyclic equations and a unit product",
    );
  for (const f of forms) {
    if (
      !f.terms.every(([e]) => degree(e) === degree(lc(f))) ||
      printPolynomial(
        new SparsePolynomial(
          alg.ring,
          f.terms.map(([e, c]) => [rotate(e, 1), c]),
        ),
      ) !== printPolynomial(f)
    )
      throw RangeError("Cyclic homogeneity could not be established");
  }
  const homogeneous = { ...source, polynomials: forms.map(printPolynomial) };
  const gb = buchberger(homogeneous, alg.remaining, 1, alg).basis.map((t) =>
    alg.parse(t),
  );
  const canonicalRing = new SparseRing(
    Array.from({ length: n }, (_, i) => String.fromCharCode(97 + i)),
    "grevlex",
  );
  const extra = new Map<string, Poly>();
  for (const f of gb) {
    const mins = source.variables.map((_, j) =>
      Math.min(...f.terms.map(([e]) => e[j])),
    );
    if (!mins.some(Boolean)) continue;
    for (let i = 0; i < n; ++i) {
      const divided = new SparsePolynomial(
        alg.ring,
        f.terms.map(([e, c]) => [rotate(minus(e, mins), i), c]),
      );
      const key = printPolynomial(
        new SparsePolynomial(canonicalRing, divided.terms),
      );
      extra.set(key, divided);
    }
  }
  const chart = {
    ...source,
    variables: source.variables.slice(0, -1),
    polynomials: [] as string[],
  };
  const ca = new Calculation(chart, alg.remaining);
  const constraints = [
    ...gb,
    ...[...extra]
      .sort(([a], [b]) => a.length - b.length)
      .slice(0, 30)
      .map(([, p]) => p),
  ];
  chart.polynomials = constraints.map((f) =>
    printPolynomial(
      new SparsePolynomial(
        ca.ring,
        f.terms.map(([e, c]) => [e.slice(0, -1), c]),
      ),
    ),
  );
  const chartBasis = buchberger(chart, ca.remaining, 1, ca).basis.map((t) =>
    ca.parse(t),
  );
  const { monomials, coordinates } = staircase(ca, chartBasis, 128);
  // Inverting the product kills its multiplication kernel. Its exact rank
  // therefore bounds the dimension of the localized ratio algebra above.
  const pivots = new Map<number, Rational[]>();
  for (const monomial of monomials) {
    const v = coordinates(monomial.map((e) => e + 1));
    for (let j = 0; j < v.length; j++) {
      if (!v[j][0]) continue;
      const row = pivots.get(j);
      if (!row) {
        const [u, d] = v[j];
        pivots.set(
          j,
          v.map((c) => ca.coefficient(times(c, [d, u]))),
        );
        break;
      }
      const c: Rational = [-v[j][0], v[j][1]];
      ca.charge(v.length - j);
      for (let k = j; k < v.length; k++)
        v[k] = ca.coefficient(plus(v[k], times(c, row[k])));
    }
  }
  alg.remaining = ca.remaining;
  return {
    chartDimension: monomials.length,
    multiplicationRank: pivots.size,
    scaleDegree: n,
    upper: n * pivots.size,
  };
}

// FGLM with a new variable priority in the same graded order.
// Columns are normal forms in the supplied finite staircase. A dependency
// yields a monic polynomial in the target order. Independent columns become
// standard monomials, and only their border needs to be visited.
export function changeBasisOrder(
  source: Ideal,
  proposal: GroebnerProposal,
  variables: readonly string[],
  budget = reductionBudget(source),
) {
  if (
    (source.characteristic !== 0 && !prime(source.characteristic)) ||
    variables.length !== source.variables.length ||
    new Set(variables).size !== variables.length ||
    variables.some((v) => !source.variables.includes(v))
  )
    throw RangeError(
      "Expected a coefficient field and a permutation of the declared variables",
    );
  const alg = new Calculation(source, budget);
  const old = proposal.basis.map((s) => alg.parse(s));
  const { monomials, coordinates } = staircase(alg, old, 512);
  const target = new SparseRing(variables, "grevlex");
  const index = source.variables.map((v) => variables.indexOf(v));
  const unit = variables.map(() => 0);
  const seen = new Set<string>([unit.join(",")]),
    queue = [unit];
  const leading: Exp[] = [],
    standard: Exp[] = [],
    basis: string[] = [];
  const pivots = new Map<number, { v: Rational[]; coeff: Rational[] }>();
  const p = alg.mod;
  function axpy(dst: Rational[], src: Rational[], c: Rational, start: number) {
    alg.charge(src.length - start);
    for (let i = start; i < src.length; i++) {
      if (!src[i][0]) continue;
      dst[i] = p
        ? [(dst[i][0] - c[0] * src[i][0]) % p, 1n]
        : alg.coefficient(
            plus(dst[i], alg.coefficient(times([-c[0], c[1]], src[i]))),
          );
    }
  }
  function scale(a: Rational, b: Rational): Rational {
    return p ? [(a[0] * b[0]) % p, 1n] : alg.coefficient(times(a, b));
  }
  while (queue.length) {
    queue.sort((a, b) => {
      const d = degree(b) - degree(a);
      if (d) return d;
      for (let i = a.length - 1; i >= 0; i--)
        if (a[i] !== b[i]) return a[i] - b[i];
      return 0;
    });
    const m = queue.pop()!;
    if (leading.some((v) => divides(v, m))) continue;
    const v = coordinates(index.map((k) => m[k]));
    const coeff = Array<Rational>(standard.length + 1).fill(zero);
    coeff[standard.length] = one;
    let independent = false;
    for (let j = 0; j < v.length; j++) {
      if (!v[j][0]) continue;
      const row = pivots.get(j),
        c = v[j];
      if (row) {
        axpy(v, row.v, c, j);
        axpy(coeff, row.coeff, c, 0);
        continue;
      }
      const inv = alg.coefficient(rational(c[1], c[0]));
      pivots.set(j, {
        v: v.map((a) => scale(a, inv)),
        coeff: coeff.map((a) => scale(a, inv)),
      });
      independent = true;
      break;
    }
    if (!independent) {
      const ms = [...standard, m];
      basis.push(
        printPolynomial(
          new SparsePolynomial(
            target,
            ms.map((e, i) => [e, alg.coefficient(coeff[i])]),
          ),
        ),
      );
      leading.push(m);
      continue;
    }
    standard.push(m);
    for (let j = 0; j < m.length; j++) {
      const next = m.map((a, i) => a + Number(i === j)),
        key = next.join(",");
      if (!seen.has(key)) {
        seen.add(key);
        queue.push(next);
      }
    }
  }
  if (standard.length !== monomials.length)
    throw RangeError("Incomplete finite staircase after change of order");
  return {
    basis,
    dimension: standard.length,
    operations: budget - alg.remaining,
  };
}
