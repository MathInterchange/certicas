import {
  format,
  one,
  zero,
  parseCoefficient,
  plus,
  times,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

export type Order = "lex" | "grevlex";
type Entry = readonly [readonly number[], Rational];
type Term = readonly [readonly number[], string | number | bigint];
function total(v: readonly number[]) {
  return v.reduce((a, b) => a + b, 0);
}
function compare(a: readonly number[], b: readonly number[], order: Order) {
  if (order === "grevlex") {
    const degree = total(a) - total(b);
    if (degree) return degree;
    for (let i = a.length - 1; i >= 0; i--)
      if (a[i] !== b[i]) return b[i] - a[i];
  } else
    for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return a[i] - b[i];
  return 0;
}
export class SparseRing {
  readonly variables: readonly string[];
  readonly order: Order;
  constructor(variables: readonly string[], order: Order) {
    if (
      !variables.length ||
      !Array.from(variables).every(
        (v) => typeof v === "string" && /^[A-Za-z][A-Za-z0-9_]*$/.test(v),
      ) ||
      new Set(variables).size !== variables.length
    )
      throw RangeError("Expected distinct indeterminates");
    if (!["lex", "grevlex"].includes(order))
      throw RangeError("Unknown monomial order");
    this.variables = Object.freeze([...variables]);
    this.order = order;
    Object.freeze(this);
  }
  constant(value: string | number | bigint) {
    return this.fromTerms([[this.variables.map(() => 0), value]]);
  }
  generator(name: string) {
    if (!this.variables.includes(name))
      throw RangeError("Unknown indeterminate");
    return this.fromTerms([[this.variables.map((v) => Number(v === name)), 1]]);
  }
  fromTerms(terms: Iterable<Term>) {
    return new SparsePolynomial(
      this,
      Array.from(terms, ([v, c]): Entry => [v, parseCoefficient(c)]),
    );
  }
}
export class SparsePolynomial {
  readonly ring: SparseRing;
  readonly terms: readonly Entry[];
  constructor(ring: SparseRing, terms: Iterable<Entry>) {
    this.ring = ring;
    const normalized = new Map<string, Entry>();
    for (const [v, c] of terms) {
      if (
        v.length !== ring.variables.length ||
        !Array.from(v).every((e) => Number.isSafeInteger(e) && e >= 0) ||
        total(v) > 128
      )
        throw RangeError("Unsupported exponent vector");
      const key = v.join(","),
        sum = plus(normalized.get(key)?.[1] ?? zero, c);
      if (sum[0]) normalized.set(key, [v, sum]);
      else normalized.delete(key);
      if (normalized.size > 10000)
        throw RangeError("Sparse polynomial exceeds the term budget");
    }
    this.terms = Object.freeze(
      [...normalized.values()]
        .sort((a, b) => compare(b[0], a[0], ring.order))
        .map(([v, c]) =>
          Object.freeze([Object.freeze([...v]), Object.freeze(c)] as const),
        ),
    );
    Object.freeze(this);
  }
  private compatible(g: SparsePolynomial) {
    if (g.ring !== this.ring) throw TypeError("Different polynomial parents");
  }
  add(g: SparsePolynomial) {
    this.compatible(g);
    return new SparsePolynomial(this.ring, [...this.terms, ...g.terms]);
  }
  scale(c: Rational) {
    return new SparsePolynomial(
      this.ring,
      this.terms.map(([v, a]) => [v, times(a, c)]),
    );
  }
  sub(g: SparsePolynomial) {
    return this.add(g.scale([-1n, 1n]));
  }
  mul(g: SparsePolynomial) {
    this.compatible(g);
    if (this.terms.length * g.terms.length > 100000)
      throw RangeError("Sparse product budget exceeded");
    return new SparsePolynomial(
      this.ring,
      this.terms.flatMap(([v, c]) =>
        g.terms.map(
          ([w, d]): Entry => [v.map((e, i) => e + w[i]), times(c, d)],
        ),
      ),
    );
  }
  pow(e: number) {
    if (!Number.isSafeInteger(e) || e < 0 || e > 128)
      throw RangeError("Unsupported exponent");
    let result = this.ring.constant(1),
      base: SparsePolynomial = this;
    while (e) {
      if (e % 2) result = result.mul(base);
      e = Math.floor(e / 2);
      if (e) base = base.mul(base);
    }
    return result;
  }
  equals(g: SparsePolynomial) {
    this.compatible(g);
    return (
      this.terms.length === g.terms.length &&
      this.terms.every(
        ([v, c], i) =>
          compare(v, g.terms[i][0], this.ring.order) === 0 &&
          format(c) === format(g.terms[i][1]),
      )
    );
  }
  quotient(g: SparsePolynomial): SparsePolynomial | undefined {
    this.compatible(g);
    if (!g.terms.length) throw RangeError("Zero divisor");
    let rest: SparsePolynomial = this;
    const q: Entry[] = [];
    const [w, [a, b]] = g.terms[0];
    while (rest.terms.length) {
      const [v, c] = rest.terms[0],
        delta = v.map((e, i) => e - w[i]);
      if (delta.some((e) => e < 0)) return;
      const term: Entry = [delta, times(c, rational(b, a))];
      q.push(term);
      rest = rest.sub(g.mul(new SparsePolynomial(this.ring, [term])));
      if (q.length > 10000) throw RangeError("Sparse division budget exceeded");
    }
    return new SparsePolynomial(this.ring, q);
  }
  toJSON() {
    return {
      base: "QQ",
      variables: this.ring.variables,
      order: this.ring.order,
      terms: this.terms.map(([v, c]) => [v, format(c)]),
    };
  }
}

export function nonzeroPoint(diff: SparsePolynomial) {
  const point: Record<string, { numerator: string; denominator: string }> =
    Object.create(null);
  for (const [axis, name] of diff.ring.variables.entries()) {
    const degree = Math.max(...diff.terms.map(([v]) => v[axis]));
    for (let k = 0; k <= degree; k++) {
      const specialized = new SparsePolynomial(
        diff.ring,
        diff.terms.map(([v, c]) => [
          v.map((e, i) => (i === axis ? 0 : e)),
          times(c, [BigInt(k) ** BigInt(v[axis]), 1n]),
        ]),
      );
      if (specialized.terms.length) {
        point[name] = { numerator: String(k), denominator: "1" };
        diff = specialized;
        break;
      }
    }
  }
  return point;
}
