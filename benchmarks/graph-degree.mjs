// Exact degree slices of a graph t = s/a in a certified rational quotient
// where multiplication by a is invertible. Every evaluation column is
// multiplied by the same unit a^d, so its dependencies are unchanged.
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparsePolynomial } from "../cas/sparse.ts";
import {
  integerCoefficients,
  integerRemainder,
} from "../cas/graded-rational.ts";
import { printPolynomial } from "../cas/groebner.ts";

export function graphDegree(basis, ring, s, d, cap, stats) {
  const n = ring.variables.length - 1;
  if (n > 11 || d < 1 || d > 6 || !Number.isInteger(d))
    throw RangeError("degree slice limit");
  const radix = 16,
    weights = ring.variables.map((_, i) => radix ** i);
  const encode = (e) => e.reduce((sum, a, i) => sum + a * weights[i], 0);
  const exponent = (h, i) => Math.floor(h / weights[i]) % radix;
  const divides = (a, b) =>
    weights.every((_, i) => exponent(a, i) <= exponent(b, i));
  const one = [1n, 1n],
    limit = 1n << 2048n;
  const rules = basis
    .map((f) => ({
      h: encode(f.terms[0][0]),
      tail: f.terms.slice(1).map(([e, c]) => [encode(e), c]),
    }))
    .sort((a, b) => a.tail.length - b.tail.length);
  const cache = new Map(),
    pivots = new Map(),
    heads = [],
    relations = [];
  stats.operations = 0;
  stats.completeDegree = -1;
  function checked(a) {
    if (a >= limit || a <= -limit) throw RangeError("2048-bit integer limit");
    return a;
  }
  function mul([a, b], [c, f]) {
    if (++stats.operations > cap)
      throw RangeError("graph slice operation limit");
    return rational(checked(a * c), checked(b * f));
  }
  function axpy(dst, row, scale) {
    for (const [j, v] of row) {
      const [a, b] = mul(scale, v),
        prior = dst.get(j);
      if (!prior) {
        if (a) dst.set(j, [a, b]);
        continue;
      }
      const [c, f] = prior;
      const numerator = checked(checked(a * f) + checked(c * b));
      if (numerator) dst.set(j, rational(numerator, checked(b * f)));
      else dst.delete(j);
    }
  }
  function normal(m) {
    if (cache.has(m)) return cache.get(m);
    const rule = rules.find((r) => divides(r.h, m)),
      row = new Map();
    if (rule) {
      for (const [k, [a, b]] of rule.tail)
        axpy(row, normal(m - rule.h + k), [-a, b]);
    } else row.set(m, one);
    cache.set(m, row);
    return row;
  }
  function* monomials(i, degree, code) {
    if (i === 0) {
      yield code + degree;
      return;
    }
    for (let k = degree; k >= 0; k--)
      yield* monomials(i - 1, degree - k, code + k * weights[i]);
  }
  for (let degree = 0; degree <= d; degree++) {
    for (const h of monomials(n, degree, 0)) {
      if (heads.some((g) => divides(g, h))) continue;
      const k = exponent(h, n);
      const m = h - k * weights[n] + (d - k) * weights[n - 1];
      const row = new Map(),
        combination = new Map([[h, one]]);
      axpy(row, normal(m), [BigInt(s) ** BigInt(k), 1n]);
      while (row.size) {
        const j = Math.min(...row.keys()),
          [a, b] = row.get(j),
          pivot = pivots.get(j);
        if (!pivot) {
          const inv = rational(b, a);
          for (const v of [row, combination])
            for (const [i, c] of v) v.set(i, mul(inv, c));
          pivots.set(j, { row, combination });
          break;
        }
        axpy(row, pivot.row, [-a, b]);
        axpy(combination, pivot.combination, [-a, b]);
      }
      if (!row.size) {
        const f = new SparsePolynomial(
          ring,
          [...combination].map(([m, c]) => [
            weights.map((_, i) => exponent(m, i)),
            c,
          ]),
        );
        if (encode(f.terms[0][0]) !== h || f.terms[0][1].toString() !== "1,1")
          throw Error("nonmonic graph relation");
        heads.push(h);
        relations.push(printPolynomial(f));
      }
    }
    stats.completeDegree = degree;
    stats.rank = pivots.size;
    stats.rows = relations.length;
  }
  return relations;
}

// A second calculation checks membership using fraction-free polynomial
// division after clearing just the powers of a needed by each individual row.
export function checkGraphRelations(basis, relations, scale, cap) {
  const ring = basis[0].ring,
    n = ring.variables.length;
  const encode = (e) => {
    if (e.length !== n || e.some((x) => x >= 16) || n > 11)
      throw RangeError("graph verifier exponent limit");
    return e.reduce((sum, a, i) => sum + a * 16 ** i, 0);
  };
  const decode = (h) =>
    ring.variables.map((_, i) => Math.floor(h / 16 ** i) % 16);
  function integral(f) {
    const c = integerCoefficients(f);
    return new Map(f.terms.map(([e], i) => [encode(e), c[i]]));
  }
  const targets = basis.map((f) => {
    const tail = integral(f),
      h = encode(f.terms[0][0]),
      leading = tail.get(h);
    tail.delete(h);
    return { h, leading, tail };
  });
  const inputs = relations.map((f) => {
    if (
      f.ring.variables.slice(0, -1).join() !== ring.variables.join() ||
      f.ring.order !== ring.order
    )
      throw Error("wrong graph parent");
    const k = Math.max(...f.terms.map(([e]) => e[n]));
    return integral(
      new SparsePolynomial(
        ring,
        f.terms.map(([e, [a, b]]) => {
          const m = e.slice(0, -1);
          m[n - 1] += k - e[n];
          return [m, [a * BigInt(scale) ** BigInt(e[n]), b]];
        }),
      ),
    );
  });
  let operations = 0;
  const degree = (h) => decode(h).reduce((a, b) => a + b, 0);
  const reduce = integerRemainder(
    inputs,
    targets,
    targets.length,
    targets.length,
    {
      compare: (a, b) => degree(a) - degree(b) || b - a,
      divides: (a, b) => {
        const e = decode(b);
        return decode(a).every((v, i) => v <= e[i]);
      },
      charge: (k) => {
        operations += k;
        if (operations > cap)
          throw RangeError("graph membership verification budget");
      },
    },
  );
  const failed = inputs.findIndex((_, i) => !reduce(i));
  return { checked: failed < 0 ? inputs.length : failed, failed, operations };
}
