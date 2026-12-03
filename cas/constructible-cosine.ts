import { SparsePolynomial, SparseRing } from "./sparse.ts";
import { nthRoot } from "../prototypes/integer-factorization/math.ts";
import {
  plus,
  times,
  rational,
  format,
  one,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

type Interval = [Rational, Rational];
const neg = (q: Rational): Rational => [-q[0], q[1]];
const cmp = (a: Rational, b: Rational) =>
  a[0] * b[1] < b[0] * a[1] ? -1 : a[0] * b[1] > b[0] * a[1] ? 1 : 0;
const scale = 1n << 40n;
function sqrtFloor(q: Rational) {
  return nthRoot((q[0] * scale * scale) / q[1], 2);
}
function gaussianPeriodValue(p: number): Formula {
  if (p === 5) return ["Divide", ["Subtract", ["Sqrt", 5], 1], 4];
  const s: Formula = ["Sqrt", 17];
  const a: Formula = ["Sqrt", ["Subtract", 34, ["Multiply", 2, s]]];
  // The other quartic period sqrt(34+2 sqrt(17)) equals a*(s+1)/4.
  const twiceOther: Formula = ["Divide", ["Multiply", a, ["Add", s, 1]], 2];
  const d: Formula = [
    "Sqrt",
    ["Subtract", ["Subtract", ["Add", 17, ["Multiply", 3, s]], a], twiceOther],
  ];
  return ["Divide", ["Add", -1, s, a, ["Multiply", 2, d]], 16];
}
// Every principal square root creates a relation r_i² = a_i in earlier
// generators. A zero reduced polynomial therefore vanishes at the real values,
// even if some of the generators are algebraically dependent.
function radicalCoordinates(candidate: Formula) {
  const ring = new SparseRing(["r1", "r2", "r3", "r4"], "lex");
  const squares: SparsePolynomial[] = [],
    seen = new Map<string, number>();
  function reduce(p: SparsePolynomial) {
    for (let i = squares.length - 1; i >= 0; i--) {
      if (!p.terms.some(([e]) => e[i] >= 2)) continue;
      let next = ring.constant(0);
      for (const [e, c] of p.terms) {
        const powers = [...e];
        powers[i] %= 2;
        const term = new SparsePolynomial(ring, [[powers, c]]);
        next = next.add(term.mul(squares[i].pow(Math.floor(e[i] / 2))));
      }
      p = next;
    }
    return p;
  }
  type Value = { poly: SparsePolynomial; bounds: Interval };
  function read(f: Formula): Value | undefined {
    const c = scalar(f);
    if (c) return { poly: ring.constant(format(c)), bounds: [c, c] };
    if (!Array.isArray(f)) return;
    const a = read(f[1]);
    if (!a) return;
    const [l, h] = a.bounds;
    if (f[0] === "Sqrt" && f.length === 2) {
      if (l[0] < 0n) return;
      const key = JSON.stringify(f);
      let i = seen.get(key);
      if (i === undefined) {
        if (squares.length === ring.variables.length) return;
        i = squares.length;
        seen.set(key, i);
        squares.push(a.poly);
      }
      return {
        poly: ring.generator(ring.variables[i]),
        bounds: [
          rational(sqrtFloor(l), scale),
          rational(sqrtFloor(h) + 1n, scale),
        ],
      };
    }
    if (f[0] === "Negate" && f.length === 2)
      return { poly: a.poly.scale([-1n, 1n]), bounds: [neg(h), neg(l)] };
    if (f.length !== 3) return;
    const b = read(f[2]);
    if (!b) return;
    const [u, v] = b.bounds;
    if (f[0] === "Add")
      return { poly: a.poly.add(b.poly), bounds: [plus(l, u), plus(h, v)] };
    if (f[0] === "Subtract")
      return {
        poly: a.poly.sub(b.poly),
        bounds: [plus(l, neg(v)), plus(h, neg(u))],
      };
    if (f[0] === "Divide" && cmp(u, v) === 0 && u[0]) {
      const inv = rational(u[1], u[0]);
      const bounds = [times(l, inv), times(h, inv)].sort(cmp) as Interval;
      return { poly: a.poly.scale(inv), bounds };
    }
    if (f[0] === "Multiply") {
      const products = [
        times(l, u),
        times(l, v),
        times(h, u),
        times(h, v),
      ].sort(cmp);
      return {
        poly: reduce(a.poly.mul(b.poly)),
        bounds: [products[0], products[3]],
      };
    }
  }
  const value = read(candidate);
  if (value) return { ...value, reduce, squares };
}
export function constructibleCosine(source: Record<string, unknown>) {
  if (
    Object.keys(source).some((k) => !["command", "requiredForm"].includes(k)) ||
    source.requiredForm !== "expression in square roots"
  )
    return;
  const cmd = source.command;
  const p = [5, 17].find(
    (n) =>
      JSON.stringify(cmd) ===
      JSON.stringify([
        "Simplify",
        ["Cos", ["Divide", ["Multiply", 2, "Pi"], n]],
      ]),
  );
  if (!p) return;
  // The roots of 1+2 sum T_j are cos(2πk/p), 1 ≤ k ≤ (p−1)/2.
  // For p=5 only the first is positive. For p=17 the first exceeds 7/8
  // by cos(t) ≥ 1-t²/2, and the second is smaller by cos(t) ≤ 1-t²/2+t⁴/24
  // using 3 < π < 22/7. Monotonicity orders all further conjugates.
  const threshold = p === 5 ? zero : rational(7n, 8n);
  function assess(raw: unknown): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The square-root expression still needs an exact annihilating identity and an isolating bound.",
      open: ["radical_identity_and_real_embedding"],
    };
    try {
      const rep = radicalCoordinates(translate(raw));
      if (!rep) return open;
      const { poly, bounds, reduce, squares } = rep,
        unit = poly.ring.constant(1);
      const twice = poly.scale([2n, 1n]);
      let prev = unit,
        cur = poly,
        sum = unit.add(twice);
      for (let j = 2; j <= (p! - 1) / 2; j++) {
        [prev, cur] = [cur, reduce(twice.mul(cur)).sub(prev)];
        sum = sum.add(cur.scale([2n, 1n]));
      }
      const artifact = {
        conductor: p,
        rootInterval: [format(threshold), format(one)],
        candidateBounds: bounds.map(format),
        radicands: squares.map((q) => q.toJSON()),
        cyclotomicResidual: sum.toJSON(),
      };
      if (cmp(bounds[1], threshold) <= 0 || cmp(bounds[0], one) > 0)
        return {
          status: "refuted",
          reason:
            "The exact radical enclosure excludes the largest real cosine conjugate.",
          point: {},
          artifact,
        };
      if (sum.terms.length || cmp(bounds[0], threshold) <= 0) return open;
      return {
        status: "proven",
        reason:
          "The geometric sum of the primitive roots gives the cosine annihilator. The candidate satisfies it exactly in its square-root tower. A directed rational enclosure selects the largest real conjugate.",
        artifact,
      };
    } catch (e) {
      if (e instanceof RangeError) return open;
      throw e;
    }
  }
  return { value: gaussianPeriodValue(p), assess };
}
