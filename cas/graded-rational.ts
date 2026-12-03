// Fraction-free degree-block identities over Q. Each intermediate row is
// scaled as a whole; removing integer content preserves its linear relation.
import { gcd } from "../prototypes/integer-factorization/math.ts";
import type { SparsePolynomial } from "./sparse.ts";
import type { DegreeWitness } from "./graded-basis.ts";

type Row = Map<number, bigint>;
type Target = { h: number; leading: bigint; tail: Row };
type Order = {
  divides: (a: number, b: number) => boolean;
  compare: (a: number, b: number) => number;
  lcm: (a: number, b: number) => number;
  charge: (n: number) => void;
};
const limit = 1n << 2048n;
function bounded(v: bigint) {
  if (v >= limit || v <= -limit)
    throw RangeError("Exact coefficient exceeds 2048 bits");
  return v;
}
export function integerCoefficients(f: SparsePolynomial) {
  let den = 1n;
  for (const [, [, b]] of f.terms) den = bounded((den / gcd(den, b)) * b);
  return f.terms.map(([, [a, b]]) => bounded(a * (den / b)));
}
export function integerRemainder(
  inputs: Row[],
  targets: Target[],
  first: number,
  end: number,
  order: Order,
) {
  const sorted = targets
    .slice(0, first)
    .sort((a, b) => a.tail.size - b.tail.size);
  const divisors = new Map<number, Target | undefined>();
  function divisor(h: number) {
    if (!divisors.has(h))
      divisors.set(
        h,
        sorted.find((r) => order.divides(r.h, h)),
      );
    return divisors.get(h);
  }
  function scale(row: Row, c: bigint) {
    if (c === 1n) return;
    order.charge(row.size);
    for (const [m, v] of row) row.set(m, bounded(c * v));
  }
  function add(row: Row, src: Row, c: bigint, shift: number) {
    order.charge(src.size);
    for (const [m, v] of src) {
      const h = m + shift,
        t = bounded((row.get(h) ?? 0n) + bounded(c * v));
      if (t) row.set(h, t);
      else row.delete(h);
    }
  }
  function primitive(row: Row) {
    let content = 0n;
    for (const v of row.values()) {
      content = gcd(content, v);
      if (content === 1n) return;
    }
    if (content > 1n) {
      order.charge(row.size);
      for (const [m, v] of row) row.set(m, v / content);
    }
  }
  function eliminate(row: Row, h: number, target: Target) {
    const c = row.get(h)!,
      g = gcd(c, target.leading);
    row.delete(h);
    scale(row, target.leading / g);
    add(row, target.tail, -c / g, h - target.h);
    primitive(row);
  }
  return (w: DegreeWitness) => {
    let row: Row;
    if (typeof w === "number") row = new Map(inputs[w]);
    else {
      row = new Map();
      const [a, b] = w.map((i) => targets[i]),
        h = order.lcm(a.h, b.h),
        g = gcd(a.leading, b.leading);
      add(row, a.tail, b.leading / g, h - a.h);
      add(row, b.tail, -a.leading / g, h - b.h);
      primitive(row);
    }
    while (row.size) {
      let next: number | undefined;
      for (const h of row.keys())
        if ((next === undefined || order.compare(h, next) > 0) && divisor(h))
          next = h;
      if (next === undefined) break;
      eliminate(row, next, divisor(next)!);
    }
    // Reduced targets have disjoint leading columns. Scaling these columns
    // by their nonzero leading coefficients preserves rank over Q.
    const coordinates = targets
      .slice(first, end)
      .map((t) => row.get(t.h) ?? 0n);
    for (let i = first; i < end; i++)
      if (row.has(targets[i].h)) eliminate(row, targets[i].h, targets[i]);
    return row.size ? undefined : coordinates;
  };
}

// Reduce only the columns needed to determine the exact division multipliers.
// The remaining columns are checked together as balanced integer digits.
export function projectedRemainder(
  inputs: Row[],
  targets: Target[],
  order: Order & { monomial: (h: number) => { degree: number } },
  stats?: { maxBoundBits: number },
) {
  const rows = [
    ...targets.map((t) => new Map([[t.h, t.leading], ...t.tail])),
    ...inputs,
  ];
  const sorted = targets
    .map((t, j) => ({
      j,
      width: [...t.tail.keys()].filter(
        (m) => order.monomial(m).degree === order.monomial(t.h).degree,
      ).length,
    }))
    .sort((a, b) => a.width - b.width);
  const current = new Map(targets.map((r, i) => [r.h, i]));
  const reducers = new Map<number, number>();
  function reducer(m: number) {
    let j = reducers.get(m);
    if (j === undefined) {
      j =
        current.get(m) ??
        sorted.find((r) => order.divides(targets[r.j].h, m))?.j ??
        -1;
      reducers.set(m, j);
    }
    return j;
  }
  const slots = new Map<number, number>();
  // Give frequent standard monomials contiguous positions in the packed rows.
  for (const t of targets)
    for (const m of t.tail.keys()) if (!slots.has(m)) slots.set(m, slots.size);
  type Projection = {
    active: Row;
    rest: Row;
    height: bigint;
    packed: Map<number, Row>;
  };
  const shifted = rows.map(() => new Map<number, Projection>());
  function project(j: number, s: number) {
    const previous = shifted[j].get(s);
    if (previous) return previous;
    const active: Row = new Map(),
      rest: Row = new Map();
    let height = 0n;
    for (const [k, c] of rows[j]) {
      const m = k + s;
      if (reducer(m) >= 0) active.set(m, c);
      else {
        let slot = slots.get(m);
        if (slot === undefined) {
          slot = slots.size;
          slots.set(m, slot);
        }
        rest.set(slot, c);
        const abs = c < 0n ? -c : c;
        if (abs > height) height = abs;
      }
    }
    const parts: Projection = { active, rest, height, packed: new Map() };
    shifted[j].set(s, parts);
    return parts;
  }
  function packed(parts: Projection, count: number) {
    const old = parts.packed.get(count);
    if (old) return old;
    const width = Math.floor(2047 / count),
      groups: Row = new Map();
    order.charge(parts.rest.size);
    for (const [slot, c] of parts.rest) {
      const k = Math.floor(slot / count);
      groups.set(
        k,
        bounded((groups.get(k) ?? 0n) + (c << BigInt(width * (slot % count)))),
      );
    }
    parts.packed.set(count, groups);
    return groups;
  }
  return (w: DegreeWitness, first: number, end: number) => {
    type Multiple = {
      part: Projection;
      n: bigint;
      d: bigint;
      coordinate?: number;
      scale: bigint;
      scaled: bigint;
    };
    const pending = new Map<number, [bigint, Multiple][]>(),
      terms: Multiple[] = [];
    let den = 1n;
    function add(
      j: number,
      s: number,
      n: bigint,
      d: bigint,
      skip?: number,
      coordinate?: number,
    ) {
      const g = gcd(n, d);
      n /= g;
      d /= g;
      den = bounded(den * (d / gcd(den, d)));
      const part = project(j, s),
        mult = { part, n, d, coordinate, scale: 0n, scaled: 0n };
      terms.push(mult);
      order.charge(part.active.size);
      for (const [k, c] of part.active) {
        if (k === skip) continue;
        const contributions = pending.get(k);
        if (contributions) contributions.push([c, mult]);
        else pending.set(k, [[c, mult]]);
      }
    }
    if (typeof w === "number") add(targets.length + w, 0, 1n, 1n);
    else {
      const [a, b] = w,
        l = order.lcm(targets[a].h, targets[b].h);
      add(a, l - targets[a].h, 1n, targets[a].leading, l);
      add(b, l - targets[b].h, -1n, targets[b].leading, l);
    }
    while (pending.size) {
      let h: number | undefined;
      for (const m of pending.keys())
        if (h === undefined || order.compare(m, h) > 0) h = m;
      const contributions = pending.get(h!)!;
      pending.delete(h!);
      let value = 0n;
      for (const [c, mult] of contributions) {
        if (mult.scale !== den) {
          mult.scaled = bounded(mult.n * (den / mult.d));
          mult.scale = den;
        }
        value = bounded(value + bounded(c * mult.scaled));
      }
      if (!value) continue;
      const j = reducer(h!),
        t = targets[j];
      if (j >= end || (j >= first && h !== t.h)) return undefined;
      add(
        j,
        h! - t.h,
        -value,
        bounded(den * t.leading),
        h,
        j >= first ? j - first : undefined,
      );
    }
    const coordinates: bigint[] = Array(end - first).fill(0n);
    let bound = 0n;
    const cleared = terms.map(({ part, n, d, coordinate }) => {
      const c = bounded(n * (den / d));
      if (coordinate !== undefined) coordinates[coordinate] = c;
      bound = bounded(bound + bounded((c < 0n ? -c : c) * part.height));
      return { part, c };
    });
    if (!bound) return coordinates;
    // Each signed digit is bounded by H. A radix exceeding 2H makes
    // equality of packed integers imply coefficientwise equality.
    const bits = bound.toString(2).length + 1;
    if (stats) stats.maxBoundBits = Math.max(stats.maxBoundBits, bits - 1);
    const count =
      [16, 12, 8, 6, 5, 4, 3, 2, 1].find((k) => bits * k <= 2047) ?? 0;
    if (!count)
      throw RangeError(
        "No packed coordinate fits the exact coefficient budget",
      );
    const residual: Row = new Map();
    for (const { part, c } of cleared) {
      const groups = packed(part, count);
      order.charge(groups.size);
      for (const [k, v] of groups) {
        const next = bounded((residual.get(k) ?? 0n) + bounded(v * c));
        if (next) residual.set(k, next);
        else residual.delete(k);
      }
    }
    return residual.size ? undefined : coordinates;
  };
}
