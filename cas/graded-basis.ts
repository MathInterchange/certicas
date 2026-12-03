// Graded reverse lexicographic reduction over a prime field. A degree witness
// names either a source generator or an S-pair of strictly earlier rows.
import { gcd } from "../prototypes/integer-factorization/math.ts";
import { SparsePolynomial } from "./sparse.ts";
import {
  integerCoefficients,
  integerRemainder,
  projectedRemainder,
} from "./graded-rational.ts";
export type DegreeWitness = number | [number, number];
type Row = Map<number, bigint>;
type Rule = { h: number; tail: Row; topWidth: number; index: number };
type Guide = { rows: Map<string, number>; lastDegree: number };
export type BorderStats = {
  operations?: number;
  atDegree?: number;
  rows?: number;
  checkpoint?: { degree: number; rows: number; operations: number };
  resumedPivots?: number;
  requiredThroughNextUpdate?: number;
};
const mod = (a: bigint, p: bigint) => ((a % p) + p) % p;
function inverse(v: bigint, p: bigint) {
  let r = 1n,
    k = p - 2n;
  while (k) {
    if (k % 2n) r = (r * v) % p;
    k /= 2n;
    v = (v * v) % p;
  }
  return r;
}

class Rows {
  readonly radix: number;
  readonly weights: number[];
  readonly exps = new Map<number, { e: number[]; degree: number }>();
  readonly rules: Rule[] = [];
  readonly stable = new Map<number, Row>();
  readonly p: bigint;
  readonly charge: (n: number) => void;
  constructor(n: number, p: bigint, charge: (n: number) => void) {
    this.p = p;
    this.charge = charge;
    if (n < 1 || n > 12)
      throw RangeError(
        "Graded monomial encoding supports one to twelve variables",
      );
    this.radix = n <= 10 ? 32 : 16;
    this.weights = Array.from({ length: n }, (_, i) => this.radix ** i);
  }
  encode(e: readonly number[]) {
    if (
      e.length !== this.weights.length ||
      e.some((v) => !Number.isInteger(v) || v < 0 || v >= this.radix)
    )
      throw RangeError("Graded exponent outside encoding");
    return e.reduce((s, v, i) => s + this.weights[i] * v, 0);
  }
  monomial(k: number) {
    let a = this.exps.get(k);
    if (a) return a;
    const e = this.weights.map((w) => Math.floor(k / w) % this.radix);
    a = { e, degree: e.reduce((x, y) => x + y, 0) };
    this.exps.set(k, a);
    return a;
  }
  compare(a: number, b: number) {
    return this.monomial(a).degree - this.monomial(b).degree || b - a;
  }
  divides(a: number, b: number) {
    const e = this.monomial(b).e;
    return this.monomial(a).e.every((v, i) => v <= e[i]);
  }
  lcm(a: number, b: number) {
    const e = this.monomial(b).e;
    return this.encode(this.monomial(a).e.map((v, i) => Math.max(v, e[i])));
  }
  scaledAdd(dst: Row, c: bigint, src: Row) {
    this.charge(src.size);
    for (const [m, v] of src) {
      const next = ((dst.get(m) ?? 0n) + c * v) % this.p;
      if (next) dst.set(m, next);
      else dst.delete(m);
    }
  }
  lead(r: Row) {
    let h: number | undefined;
    for (const m of r.keys())
      if (h === undefined || this.compare(m, h) > 0) h = m;
    return h!;
  }
  convert(f: SparsePolynomial, affine: boolean) {
    const row: Row = new Map();
    const degree = f.terms[0][0].reduce((x, y) => x + y, 0);
    for (const [e, [a, b]] of f.terms) {
      const m = this.encode(e);
      if (affine || this.monomial(m).degree === degree) {
        if (b !== 1n)
          throw RangeError("Expected normalized prime-field coefficients");
        row.set(m, mod(a, this.p));
      }
    }
    return row;
  }
  rule(h: number, tail: Row): Rule {
    const degree = this.monomial(h).degree;
    return {
      h,
      tail,
      index: this.rules.length,
      topWidth: [...tail.keys()].filter(
        (m) => this.monomial(m).degree === degree,
      ).length,
    };
  }
  // Divide each polynomial as a whole so identical terms cancel before
  // their multiples are reduced. Useful when monomial normal forms are dense.
  polynomialReducer(d: number) {
    if (d >= this.radix) throw RangeError("Graded degree bound");
    const prior = [...this.rules].sort((a, b) => a.topWidth - b.topWidth);
    const divisors = new Map<number, Rule | undefined>();
    const delay = this.p > 0xffffffffn && this.p < 1n << 1008n;
    const flush = 1n << 2045n;
    function divisorFor(h: number, alg: Rows) {
      if (!divisors.has(h))
        divisors.set(
          h,
          prior.find((r) => alg.divides(r.h, h)),
        );
      return divisors.get(h);
    }
    return (w: DegreeWitness, inputs: Row[]) => {
      const pending: Row = new Map(),
        normal: Row = new Map();
      const add = (c: bigint, src: Row, shift: number) => {
        this.charge(src.size);
        for (const [m, v] of src) {
          const h = m + shift,
            row = divisorFor(h, this) ? pending : normal;
          let t = (row.get(h) ?? 0n) + c * v;
          if (!delay || t >= flush || t <= -flush) t %= this.p;
          if (t) row.set(h, t);
          else row.delete(h);
        }
      };
      if (typeof w === "number") add(1n, inputs[w], 0);
      else {
        const [a, b] = w.map((i) => this.rules[i]),
          h = this.lcm(a.h, b.h);
        add(1n, a.tail, h - a.h);
        add(-1n, b.tail, h - b.h);
      }
      while (pending.size) {
        const h = this.lead(pending),
          c = pending.get(h)! % this.p;
        pending.delete(h);
        if (c) {
          const rule = divisors.get(h)!;
          add(-c, rule.tail, h - rule.h);
        }
      }
      if (delay)
        for (const [m, v] of normal) {
          const c = v % this.p;
          if (c) normal.set(m, c);
          else normal.delete(m);
        }
      return normal;
    };
  }
  reducer(d: number) {
    if (d >= this.radix) throw RangeError("Graded degree bound");
    const sorted = [...this.rules].sort((a, b) => a.topWidth - b.topWidth),
      transient = new Map<number, Row>();
    // New rows in this batch can change degree-d normal forms. Only lower
    // degrees can be reused by subsequent batches.
    const nf = (m: number): Row => {
      const cache = this.monomial(m).degree < d ? this.stable : transient;
      const prior = cache.get(m);
      if (prior) return prior;
      const rule = sorted.find((g) => this.divides(g.h, m)),
        row: Row = new Map();
      if (!rule) row.set(m, 1n);
      else
        for (const [k, v] of rule.tail)
          this.scaledAdd(row, -v, nf(m - rule.h + k));
      cache.set(m, row);
      return row;
    };
    return (w: DegreeWitness, inputs: Row[]): Row => {
      const row: Row = new Map();
      if (typeof w === "number") {
        for (const [m, v] of inputs[w]) this.scaledAdd(row, v, nf(m));
      } else {
        const [a, b] = w.map((i) => this.rules[i]);
        const l = this.lcm(a.h, b.h);
        for (const [m, c] of a.tail) this.scaledAdd(row, c, nf(l - a.h + m));
        for (const [m, c] of b.tail) this.scaledAdd(row, -c, nf(l - b.h + m));
      }
      return row;
    };
  }
}

export function gradedBorder(
  polys: SparsePolynomial[],
  p: bigint,
  affine: boolean,
  cap: number,
  stats: BorderStats = {},
  learn?: Guide,
  guide?: Guide,
  options: {
    wholePolynomial?: boolean;
    completeIntersection?: boolean;
    lastDegree?: number;
    reverseMultiples?: boolean;
    repivot?: boolean;
    byMeanWidth?: boolean;
    memoizeFromDegree?: number;
  } = {},
) {
  let spent = 0;
  const alg = new Rows(polys[0].ring.variables.length, p, (k) => {
    spent += k;
    stats.operations = Math.min(spent, cap);
    if (spent > cap) {
      if (options.memoizeFromDegree !== undefined)
        stats.requiredThroughNextUpdate = spent;
      throw RangeError("prime-field term-operation budget exhausted");
    }
  });
  const inputs = polys.map((f) => alg.convert(f, affine)),
    byDegree = new Map<number, number[]>();
  for (const [i, row] of inputs.entries()) {
    const d = alg.monomial(alg.lead(row)).degree;
    if (!byDegree.has(d)) byDegree.set(d, []);
    byDegree.get(d)!.push(i);
  }
  const predicted = options.completeIntersection;
  let standard = [0],
    hilbert = [1];
  if (predicted) {
    if (polys.length !== alg.weights.length)
      throw RangeError("Hilbert prediction requires a square system");
    for (const f of inputs) {
      const degree = alg.monomial(alg.lead(f)).degree,
        next = Array<number>(hilbert.length + degree - 1).fill(0);
      for (let i = 0; i < hilbert.length; i++)
        for (let j = 0; j < degree; j++) next[i + j] += hilbert[i];
      hilbert = next;
    }
  }
  const pending = new Map<number, Set<number>>(),
    witness: DegreeWitness[] = [];
  for (let d = 1; byDegree.size || pending.size; d++) {
    if (
      (guide && d > guide.lastDegree) ||
      (options.lastDegree !== undefined && d > options.lastDegree)
    )
      break;
    stats.atDegree = d;
    if (d === options.memoizeFromDegree)
      stats.checkpoint = {
        degree: d - 1,
        rows: alg.rules.length,
        operations: spent,
      };
    if (stats.checkpoint) stats.resumedPivots = 0;
    const reduce =
        options.wholePolynomial && d < (options.memoizeFromDegree ?? Infinity)
          ? alg.polynomialReducer(d)
          : alg.reducer(d),
      pivots = new Map<number, { tail: Row; w: DegreeWitness }>();
    const available = new Set<number>();
    if (predicted)
      for (const m of standard)
        for (const axis of alg.weights) {
          const h = m + axis;
          if (!alg.rules.some((r) => alg.divides(r.h, h))) available.add(h);
        }
    const required = available.size - (hilbert[d] ?? 0);
    function productive(w: DegreeWitness) {
      if (predicted && pivots.size === required) return;
      const key = JSON.stringify(w);
      if (guide && !guide.rows.has(key)) return;
      const r = reduce(w, inputs);
      while (r.size) {
        const h = alg.lead(r),
          c = r.get(h)!,
          pivot = pivots.get(h);
        r.delete(h);
        if (pivot) {
          alg.scaledAdd(r, -c, pivot.tail);
          continue;
        }
        if (alg.monomial(h).degree !== d)
          throw RangeError("Degree fall requires an earlier batch");
        if (guide && !options.repivot && guide.rows.get(key) !== h)
          throw RangeError("Lift changed a leading monomial");
        const u = inverse(c, p);
        alg.charge(r.size);
        for (const [m, v] of r) r.set(m, mod(v * u, p));
        pivots.set(h, { tail: r, w });
        if (stats.checkpoint) stats.resumedPivots = pivots.size;
        if (learn) {
          learn.rows.set(key, h);
          learn.lastDegree = d;
        }
        return;
      }
      if (guide) throw RangeError("Lift lost a productive relation");
    }
    for (const i of byDegree.get(d) ?? []) productive(i);
    byDegree.delete(d);
    const multiples = [...(pending.get(d) ?? [])];
    if (options.byMeanWidth) {
      // Try common multiples with shorter homogeneous reducers first.
      const widths = new Map<number, number>();
      for (const h of multiples) {
        const divisors = alg.rules.filter((r) => alg.divides(r.h, h));
        widths.set(
          h,
          divisors.reduce((sum, r) => sum + r.topWidth, 0) / divisors.length,
        );
      }
      multiples.sort((a, b) => widths.get(a)! - widths.get(b)! || b - a);
    } else if (options.reverseMultiples) multiples.sort((a, b) => b - a);
    for (const l of multiples) {
      if (predicted && pivots.size === required) break;
      const divisors = alg.rules.filter((r) => alg.divides(r.h, l)),
        parents = divisors.map((_, i) => i);
      function root(i: number) {
        while (parents[i] !== i) i = parents[i];
        return i;
      }
      // Smaller common multiples and relatively prime leading terms already
      // connect some divisors. Only link different components at this lcm.
      for (let i = 0; i < divisors.length; i++)
        for (let j = 0; j < i; j++) {
          if (root(i) === root(j)) continue;
          const a = divisors[i].h,
            b = divisors[j].h;
          if (
            alg.lcm(a, b) !== l ||
            alg.monomial(a).degree + alg.monomial(b).degree === d
          )
            parents[root(i)] = root(j);
        }
      for (let i = 1; i < divisors.length; i++)
        if (root(i) !== root(0)) {
          productive([divisors[0].index, divisors[i].index]);
          parents[root(i)] = root(0);
        }
    }
    pending.delete(d);
    for (const [h, { tail, w }] of [...pivots].sort(([a], [b]) =>
      alg.compare(a, b),
    )) {
      for (const [m, c] of [...tail]) {
        const other = pivots.get(m);
        if (other) {
          tail.delete(m);
          alg.scaledAdd(tail, -c, other.tail);
        }
      }
      for (const g of alg.rules) {
        const l = alg.lcm(g.h, h),
          ld = alg.monomial(l).degree;
        if (ld === alg.monomial(g.h).degree + d) continue;
        if (!pending.has(ld)) pending.set(ld, new Set());
        pending.get(ld)!.add(l);
      }
      witness.push(w);
      alg.rules.push(alg.rule(h, tail));
    }
    stats.rows = alg.rules.length;
    if (predicted) {
      if (pivots.size !== required)
        throw RangeError("Incomplete predicted Hilbert block");
      standard = [...available].filter((h) => !pivots.has(h));
      if (!standard.length) break;
    }
  }
  const ring = polys[0].ring;
  const basis = alg.rules.map(
    ({ h, tail }) =>
      new SparsePolynomial(
        ring,
        [h, ...tail.keys()].map((m) => [
          alg.monomial(m).e,
          [m === h ? 1n : mod(tail.get(m)!, p), 1n],
        ]),
      ),
  );
  return { basis, witness };
}

export function guidedBasis(
  polys: SparsePolynomial[],
  p: bigint,
  cap: number,
  top: BorderStats = {},
  lift: BorderStats = {},
) {
  const guide: Guide = { rows: new Map(), lastDegree: 0 };
  const dense =
    polys.length === polys[0].ring.variables.length && polys.length >= 10;
  const options = { wholePolynomial: dense, byMeanWidth: dense };
  gradedBorder(polys, p, false, cap, top, guide, undefined, {
    ...options,
    completeIntersection: dense,
  });
  return gradedBorder(
    polys,
    p,
    true,
    cap - (top.operations ?? 0),
    lift,
    undefined,
    guide,
    options,
  );
}

// Verify blocks as linear identities independently of the selection of pairs.
// An invertible coefficient matrix transfers membership to every target row.
export function checkDegreeWitness(
  polys: SparsePolynomial[],
  basis: SparsePolynomial[],
  raw: unknown,
  p: bigint,
  charge: (n: number) => void,
  stats?: { maxBoundBits: number },
) {
  if (!Array.isArray(raw) || raw.length !== basis.length || !basis.length)
    return false;
  // Full rank modulo this prime also implies full rank over the rationals.
  const rankPrime = p || 1073741827n;
  const alg = new Rows(polys[0].ring.variables.length, rankPrime, charge);
  const encode = (f: SparsePolynomial) => {
    if (p) return alg.convert(f, true);
    const coeff = integerCoefficients(f);
    return new Map(f.terms.map(([e], i) => [alg.encode(e), coeff[i]]));
  };
  const inputs = polys.map(encode);
  const targets = basis.map((f) => {
    const tail = encode(f),
      h = alg.lead(tail),
      leading = tail.get(h)!;
    tail.delete(h);
    return { h, tail, leading };
  });
  const projected =
    !p && polys.length >= 10
      ? projectedRemainder(inputs, targets, alg, stats)
      : undefined;
  for (let first = 0; first < targets.length;) {
    const d = alg.monomial(targets[first].h).degree;
    if (!d || (first && alg.monomial(targets[first - 1].h).degree >= d))
      return false;
    let end = first + 1;
    while (end < targets.length && alg.monomial(targets[end].h).degree === d)
      end++;
    const reduce =
        p && polys.length >= 10 ? alg.polynomialReducer(d) : alg.reducer(d),
      exact = p
        ? undefined
        : projected
          ? (w: DegreeWitness) => projected(w, first, end)
          : integerRemainder(inputs, targets, first, end, alg),
      pivots = new Map<number, bigint[]>();
    for (let i = first; i < end; i++) {
      const w = raw[i];
      if (typeof w === "number") {
        if (
          !Number.isInteger(w) ||
          w < 0 ||
          w >= inputs.length ||
          alg.monomial(alg.lead(inputs[w])).degree !== d
        )
          return false;
      } else {
        if (
          !Array.isArray(w) ||
          w.length !== 2 ||
          w.some((j) => !Number.isInteger(j) || j < 0 || j >= first)
        )
          return false;
        if (
          alg.monomial(alg.lcm(targets[w[0]].h, targets[w[1]].h)).degree !== d
        )
          return false;
      }
      const coeff: bigint[] = [];
      if (exact) {
        const coordinates = exact(w as DegreeWitness);
        if (!coordinates) return false;
        coeff.push(...coordinates.map((c) => c % rankPrime));
      } else {
        const residual = reduce(w as DegreeWitness, inputs);
        for (let j = first; j < end; j++) {
          const { h, tail } = targets[j],
            c = residual.get(h) ?? 0n;
          coeff.push(c);
          if (c) {
            residual.delete(h);
            alg.scaledAdd(residual, -c, tail);
          }
        }
        if (residual.size) return false;
      }
      for (let j = 0; j < coeff.length; j++) {
        const c = coeff[j];
        if (!c) continue;
        const row = pivots.get(j);
        charge(coeff.length - j);
        if (!row) {
          const u = inverse(c, rankPrime);
          pivots.set(
            j,
            coeff.map((v) => mod(v * u, rankPrime)),
          );
          break;
        }
        for (let k = j; k < coeff.length; k++)
          coeff[k] = (coeff[k] - c * row[k]) % rankPrime;
      }
    }
    if (pivots.size !== end - first) return false;
    for (let j = first; j < end; j++)
      alg.rules.push(alg.rule(targets[j].h, targets[j].tail));
    first = end;
  }
  return true;
}

export function rationalGuidedBasis(
  input: SparsePolynomial[],
  cap: number,
  charge: (n: number) => void,
) {
  // Each modulus is k*2^m+1 with odd k < 2^m. The power test proves primality.
  const dense = input.length >= 10;
  const p = dense ? (643n << 806n) + 1n : (193n << 540n) + 1n;
  let a = 3n,
    v = 1n;
  for (let n = p / 2n; n; n /= 2n) {
    if (n % 2n) v = (v * a) % p;
    a = (a * a) % p;
  }
  if (v !== p - 1n) throw Error("Invalid graded lifting prime");
  const modular = input.map((f) => {
    const ints = integerCoefficients(f);
    if (ints[0] % p === 0n)
      throw RangeError("A leading coefficient vanished at the lifting prime");
    return new SparsePolynomial(
      f.ring,
      f.terms.map(([e], j) => [e, [((ints[j] % p) + p) % p, 1n]]),
    );
  });
  const { basis, witness } = guidedBasis(modular, p, cap);
  const lifted = basis.map((f) => {
    let common = 1n;
    return new SparsePolynomial(
      f.ring,
      f.terms.map(([e, [v]]) => {
        if (dense) {
          charge(1);
          let a = (v * common) % p;
          if (2n * a > p) a -= p;
          if (2n * a * a <= p) {
            const g = gcd(a, common);
            return [e, [a / g, common / g]];
          }
        }
        let a = p,
          b = v,
          c = 0n,
          d = 1n;
        while (2n * b * b > p) {
          charge(1);
          const q = a / b;
          [a, b] = [b, a - q * b];
          [c, d] = [d, c - q * d];
        }
        if (!d || 2n * d * d > p)
          throw RangeError(
            "Graded coefficient exceeds rational reconstruction range",
          );
        if (d < 0n) {
          b = -b;
          d = -d;
        }
        if (dense) {
          const l = (common / gcd(common, d)) * d;
          common = l <= p / l / 2n ? l : d;
        }
        return [e, [b, d]];
      }),
    );
  });
  return { basis: lifted, witness };
}
