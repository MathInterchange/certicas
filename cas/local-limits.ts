// Analytic germs represented by a quotient of two Taylor jets in h=x-center.
// An array of length N asserts coefficients through order N-1 with O(h^N)
// remainder. Removing a common zero must shorten this precision.
import { numberValue, type Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import {
  format,
  plus,
  times,
  one,
  zero,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const precision = 17;
type Jet = Rational[];
type Germ = { n: Jet; d: Jet };
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const scale = (a: Rational[], c: Rational) => a.map((v) => times(v, c));
const neg = (a: Rational): Rational => [-a[0], a[1]];
const ratio = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const order = (a: Jet) => a.findIndex((c) => c[0] !== 0n);
const jet = (v: Rational, len = precision): Jet =>
  Array.from({ length: len }, (_, i) => (i === 0 ? v : zero));
const constant = (v: Rational): Germ => ({ n: jet(v), d: jet(one) });
function product(a: Jet, b: Jet) {
  return Array.from({ length: Math.min(a.length, b.length) }, (_, i) => {
    let v = zero;
    for (let j = 0; j <= i; j++)
      if (a[j][0] && b[i - j][0]) v = plus(v, times(a[j], b[i - j]));
    return v;
  });
}
function combine(a: Germ, b: Germ, op: string): Germ | undefined {
  if (op === "Divide")
    return order(b.n) < 0
      ? undefined
      : { n: product(a.n, b.d), d: product(a.d, b.n) };
  if (op === "Multiply") return { n: product(a.n, b.n), d: product(a.d, b.d) };
  const l = product(a.n, b.d),
    r = product(b.n, a.d);
  return {
    n: l
      .slice(0, r.length)
      .map((v, i) => plus(v, op === "Subtract" ? neg(r[i]) : r[i])),
    d: product(a.d, b.d),
  };
}
function regular(a: Germ): Jet | undefined {
  const k = order(a.d);
  if (k < 0 || a.n.slice(0, k).some((c) => c[0]) || a.n.length <= k) return;
  const n = a.n.slice(k),
    d = a.d.slice(k),
    q: Jet = [];
  for (let i = 0; i < Math.min(n.length, d.length); i++) {
    let v = n[i];
    for (let j = 1; j <= i; j++) v = plus(v, neg(times(d[j], q[i - j])));
    q.push(ratio(v, d[0]));
  }
  return q;
}
// Use the differential identities E'=A'E, S'=A'C, C'=-A'S and L'=A'/A.
function elementary(op: string, a: Germ): Germ | undefined {
  const v = regular(a);
  if (!v) return;
  if (op === "Ln") {
    if (v[0][0] !== v[0][1]) return;
    const derivative = v.slice(1).map((c, i) => times(c, [BigInt(i + 1), 1n]));
    const q = regular({ n: derivative, d: v });
    if (!q && derivative.length) return;
    const l = [
      zero,
      ...(q ?? []).map((c, i) => times(c, rational(1n, BigInt(i + 1)))),
    ];
    return { n: l, d: jet(one, l.length) };
  }
  if (v[0][0] !== 0n) return;
  const e: Jet = [one],
    s: Jet = [zero],
    c: Jet = [one];
  const coefficient = (f: Jet, i: number) => {
    let t = zero;
    for (let j = 1; j <= i; j++)
      t = plus(t, times(times(v[j], f[i - j]), rational(BigInt(j), BigInt(i))));
    return t;
  };
  for (let i = 1; i < v.length; i++) {
    if (op === "Exp") e.push(coefficient(e, i));
    else {
      s.push(coefficient(c, i));
      c.push(neg(coefficient(s, i)));
    }
  }
  return {
    n: op === "Exp" ? e : op === "Cos" ? c : s,
    d: op === "Tan" ? c : jet(one, v.length),
  };
}
function germ(f: Formula, x: string, center: number): Germ | undefined {
  if (f === x) {
    const a = constant([BigInt(center), 1n]);
    a.n[1] = one;
    return a;
  }
  if (typeof f === "number" && Number.isSafeInteger(f))
    return constant([BigInt(f), 1n]);
  if (!Array.isArray(f)) return;
  const [op, l, r] = f;
  if (f.length === 2) {
    const a = germ(l, x, center);
    if (!a) return;
    if (op === "Negate") return { n: scale(a.n, [-1n, 1n]), d: a.d };
    if (["Sin", "Cos", "Tan", "Ln", "Exp"].includes(op))
      return elementary(op, a);
  }
  if (f.length !== 3) return;
  const a = germ(l, x, center);
  if (!a) return;
  if (
    op === "Power" &&
    typeof r === "number" &&
    Number.isInteger(r) &&
    r !== 0 &&
    Math.abs(r) <= 24
  ) {
    let b = constant(one);
    for (let j = 0; j < Math.abs(r); j++) b = combine(b, a, "Multiply")!;
    return r > 0 ? b : combine(constant(one), b, "Divide");
  }
  if (["Add", "Subtract", "Multiply", "Divide"].includes(op)) {
    const b = germ(r, x, center);
    if (b) return combine(a, b, op);
  }
}
const Q = new SparseRing(["unused"], "lex");
export function scalar(f: Formula): Rational | undefined {
  // A submitted constant cannot contain free variables or unevaluated heads.
  const closed = (v: Formula): boolean =>
    typeof v === "number" ||
    (typeof v === "object" && Array.isArray(v) && v.slice(1).every(closed));
  if (!closed(f)) return;
  const q = expand(Q, f);
  if (q) return q.terms[0]?.[1] ?? zero;
}
export function finiteLimit(f: Formula, x: string, center: number) {
  const direct = germ(f, x, center);
  let a = direct,
    exponential = false;
  if (!a && node(f, "Power", 2)) {
    const base = germ(f[1], x, center),
      exponent = germ(f[2], x, center);
    const logarithm = base && elementary("Ln", base);
    if (logarithm && exponent) {
      a = combine(logarithm, exponent, "Multiply");
      exponential = true;
    }
  }
  if (!a) return;
  const d = order(a.d);
  if (d < 0 || a.n.length <= d || a.n.slice(0, d).some((c) => c[0])) return;
  const top = a.n[d],
    bottom = a.d[d],
    c = ratio(top, bottom);
  const value: Formula = exponential
    ? c[0] === 0n
      ? 1
      : ["Exp", numberValue(c)]
    : numberValue(c);
  function assess(candidate: Formula): Verdict {
    const v = translate(candidate);
    const proposed = exponential
      ? node(v, "Exp", 1)
        ? scalar(v[1])
        : v === 1
          ? zero
          : v === "ExponentialE"
            ? one
            : undefined
      : scalar(v);
    if (!proposed || plus(top, neg(times(proposed, bottom)))[0] !== 0n)
      return {
        status: "unchecked",
        reason:
          "The candidate leaves the exact leading-coefficient identity open.",
        open: ["limit_residual"],
      };
    return {
      status: "proven",
      reason:
        "Both Taylor jets have analytic remainders near the center. The first nonzero denominator coefficient proves punctured definedness. After subtracting the proposed limit times the denominator, all coefficients through that order vanish." +
        (exponential
          ? " The base tends to one and is locally positive. Continuity of the real exponential transfers the exponent limit."
          : ""),
      artifact: {
        center,
        direction: "two-sided",
        denominatorOrder: d,
        numeratorPrefix: a!.n.slice(0, d + 1).map(format),
        denominatorCoefficient: format(bottom),
        residualOrderAtLeast: d + 1,
        exponential,
      },
    };
  }
  return { value, assess, domains: { [x]: "real" } };
}
// Reciprocal substitution is used only on the positive tail.
export function reciprocalJet(f: Formula, x: string, logPower = false) {
  const change = (v: Formula): Formula =>
    v === x
      ? ["Divide", 1, x]
      : typeof v === "object" && Array.isArray(v)
        ? [v[0], ...v.slice(1).map((a) => change(a as Formula))]
        : v;
  if (logPower) {
    if (!node(f, "Power", 2)) return;
    const a = germ(change(f[1]), x, 0),
      b = germ(change(f[2]), x, 0);
    const l = a && elementary("Ln", a);
    const q = l && b && combine(l, b, "Multiply");
    return q && regular(q);
  }
  const q = germ(change(f), x, 0);
  return q && regular(q);
}
