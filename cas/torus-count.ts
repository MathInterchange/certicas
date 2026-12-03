import {
  standardMonomials,
  type Ideal,
  type GroebnerProposal,
} from "./groebner.ts";
import {
  zero,
  one,
  plus,
  times,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

// In each local factor of the complex Artin algebra, Tr(M_f) is the
// multiplicity times evaluation at its point. Weighting by x1...xn kills
// precisely the factors on the coordinate hyperplanes. Each other factor
// contributes rank one, even for a non-reduced ideal.
export function torusTraceRank(ideal: Ideal, basis: GroebnerProposal) {
  if (ideal.characteristic !== 0)
    throw RangeError("Expected a characteristic-zero trace form");
  const { monomials, coordinates } = standardMonomials(ideal, basis, 48);
  const d = monomials.length,
    vars = ideal.variables;
  const plusExp = (a: number[], b: number[]) => a.map((v, i) => v + b[i]);
  const columns = vars.map((_, k) =>
    monomials.map((m) => coordinates(m.map((e, j) => e + Number(j === k)))),
  );
  const cache = new Map<string, Rational[]>(
    monomials.map((m, i) => [
      m.join(","),
      monomials.map((_, j) => (i === j ? one : zero)),
    ]),
  );
  function normal(m: number[]): Rational[] {
    const key = m.join(","),
      saved = cache.get(key);
    if (saved) return saved;
    const axis = m.findIndex((k) => k > 0);
    const previous = normal(m.map((e, i) => e - Number(i === axis)));
    const value: Rational[] = Array(d).fill(zero);
    for (const [j, c] of previous.entries())
      if (c[0]) {
        for (const [i, t] of columns[axis][j].entries())
          if (t[0]) value[i] = plus(value[i], times(c, t));
      }
    cache.set(key, value);
    return value;
  }
  const traces = monomials.map((m) =>
    monomials.reduce((sum, b, i) => plus(sum, normal(plusExp(m, b))[i]), zero),
  );
  const traceOf = (m: number[]) =>
    normal(m).reduce(
      (s, c, i) => (c[0] ? plus(s, times(c, traces[i])) : s),
      zero,
    );
  const gram = monomials.map((a) =>
    monomials.map((b) => traceOf(plusExp(a, b).map((e) => e + 1))),
  );
  let rank = 0;
  for (let col = 0; col < d; col++) {
    const pivot = gram.findIndex((r, i) => i >= rank && r[col][0] !== 0n);
    if (pivot < 0) continue;
    [gram[pivot], gram[rank]] = [gram[rank], gram[pivot]];
    const [n, h] = gram[rank][col];
    for (let i = rank + 1; i < d; i++)
      if (gram[i][col][0]) {
        const factor = times(gram[i][col], rational(-h, n));
        for (let j = col; j < d; j++)
          gram[i][j] = plus(gram[i][j], times(factor, gram[rank][j]));
      }
    rank++;
  }
  return { quotientDimension: d, torusPoints: rank };
}
