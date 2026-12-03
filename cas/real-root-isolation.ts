import { gcd } from "../prototypes/integer-factorization/math.ts";
import {
  boundedCoefficients,
  format,
  parseCoefficient,
  plus,
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const abs = (n: bigint) => (n < 0n ? -n : n);
const sign = (n: bigint) => (n < 0n ? -1 : n > 0n ? 1 : 0);
const midpoint = (a: Rational, b: Rational) => times(plus(a, b), [1n, 2n]);
const less = (a: Rational, b: Rational) => a[0] * b[1] < b[0] * a[1];
function integerForm(p: Rational[]) {
  const d = p.reduce((s, [, b]) => (s / gcd(s, b)) * b, 1n);
  return { p: p.map(([n, v]) => n * (d / v)), d };
}
function at(p: bigint[], [n, d]: Rational) {
  let y = p.at(-1)!,
    q = 1n;
  for (let i = p.length - 2; i >= 0; i--) {
    q *= d;
    y = y * n + p[i] * q;
  }
  return y;
}
function primitive(p: bigint[]) {
  while (p.length && !p.at(-1)) p.pop();
  const g = p.reduce((g, n) => gcd(g, n), 0n);
  return g > 1n ? p.map((v) => v / g) : p;
}
function sturm(p: bigint[]) {
  const rows = [
    primitive(p.slice()),
    primitive(p.slice(1).map((v, i) => v * BigInt(i + 1))),
  ];
  if (!rows[1].length) throw RangeError("Constant eliminant");
  while (rows.at(-1)!.length > 1) {
    const divisor = rows.at(-1)!,
      lead = divisor.at(-1)!;
    let r = rows.at(-2)!;
    while (r.length >= divisor.length) {
      const offset = r.length - divisor.length,
        c = r.at(-1)! * BigInt(sign(lead));
      r = primitive(
        r.map(
          (v, i) => abs(lead) * v - (i < offset ? 0n : c * divisor[i - offset]),
        ),
      );
    }
    if (!r.length) throw RangeError("Eliminant has a multiple root");
    rows.push(r.map((v) => -v));
  }
  return rows;
}
function changes(signs: number[]) {
  let prev = 0,
    count = 0;
  for (const s of signs)
    if (s) {
      if (prev && s !== prev) count++;
      prev = s;
    }
  return count;
}
export function realLifts(elim: unknown, maps: unknown[], bits?: number) {
  const { p } = integerForm(boundedCoefficients(elim, 96)),
    seq = sturm(p),
    map = maps.map((m) => integerForm(boundedCoefficients(m, 96)));
  const bound =
    2n +
    p.slice(0, -1).reduce((a, c) => (a > abs(c) ? a : abs(c)), 0n) /
      abs(p.at(-1)!);
  const variations = (x: Rational) => changes(seq.map((f) => sign(at(f, x))));
  const left: Rational = [-bound, 1n],
    right: Rational = [bound, 1n],
    v0 = variations(left),
    v1 = variations(right);
  const precision = bits === undefined ? (p.length > 65 ? 224 : 112) : bits;
  if (!Number.isInteger(precision) || precision < 112 || precision > 512)
    throw RangeError("Unsupported lift precision");
  const scale = 1n << BigInt(precision);
  function slope(a: Rational, b: Rational) {
    const radius =
      1n + [a, b].reduce((s, [n, d]) => (s > abs(n) / d ? s : abs(n) / d), 0n);
    return map.reduce((limit, { p, d }) => {
      let value = 0n;
      for (let i = p.length - 1; i > 0; i--)
        value = value * radius + BigInt(i) * abs(p[i]);
      const upper = 1n + value / d;
      return limit > upper ? limit : upper;
    }, 1n);
  }
  const narrow = (a: Rational, b: Rational, L: bigint) =>
    (b[0] * a[1] - a[0] * b[1]) * L * scale <= a[1] * b[1];
  function samples(a: Rational, b: Rational) {
    const t = midpoint(a, b);
    return map.map(({ p, d }) => {
      const y = (at(p, t) * scale) / (d * t[1] ** BigInt(p.length - 1));
      return format(rational(y, scale));
    });
  }
  function propose() {
    const intervals: string[][] = [],
      solutions: string[][] = [];
    function split(
      a: Rational,
      b: Rational,
      va: number,
      vb: number,
      depth: number,
    ) {
      if (va === vb) return;
      if (depth > 512) throw RangeError("Root isolation depth exceeded");
      if (va - vb === 1) {
        const L = slope(a, b),
          sa = sign(at(p, a));
        for (let i = 0; !narrow(a, b, L); i++) {
          if (i > 2048) throw RangeError("Root refinement depth exceeded");
          const m = midpoint(a, b),
            sm = sign(at(p, m));
          if (!sm) {
            a = m;
            b = m;
            break;
          }
          if (sm === sa) a = m;
          else b = m;
        }
        intervals.push([format(a), format(b)]);
        solutions.push(samples(a, b));
        return;
      }
      let m = midpoint(a, b);
      while (!at(p, m)) m = midpoint(a, m);
      const vm = variations(m);
      split(a, m, va, vm, depth + 1);
      split(m, b, vm, vb, depth + 1);
    }
    split(left, right, v0, v1, 0);
    return { realIntervals: intervals, solutions };
  }
  function check(intervals: unknown, solutions: unknown) {
    if (
      !Array.isArray(intervals) ||
      !Array.isArray(solutions) ||
      intervals.length !== v0 - v1 ||
      solutions.length !== intervals.length
    )
      return false;
    let last: Rational | undefined;
    for (const [i, pair] of intervals.entries()) {
      if (!Array.isArray(pair) || pair.length !== 2) return false;
      const [a, b] = pair.map(parseCoefficient);
      if (
        less(b, a) ||
        less(a, left) ||
        less(right, b) ||
        (last && !less(last, a))
      )
        return false;
      if (less(a, b)) {
        if (
          !at(p, a) ||
          !at(p, b) ||
          variations(a) - variations(b) !== 1 ||
          !narrow(a, b, slope(a, b))
        )
          return false;
      } else if (at(p, a)) return false;
      if (JSON.stringify(samples(a, b)) !== JSON.stringify(solutions[i]))
        return false;
      last = b;
    }
    return true;
  }
  return { propose, check };
}
