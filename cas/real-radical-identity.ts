import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  format,
  plus,
  times,
  rational,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { nthRoot } from "../prototypes/integer-factorization/math.ts";
import { scalar } from "./local-limits.ts";
import type { Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import { rationalResult } from "./constant-value.ts";
const node = (
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function degree(f: Formula) {
  if (node(f, "Sqrt", 1)) return 2;
  if (node(f, "Root", 2) && (f[2] === 2 || f[2] === 3)) return f[2];
}
function factors(q: Rational) {
  const out = new Map<number, number>();
  for (const [i, n] of q.entries()) {
    if (n <= 0n || n > 1_000_000_000n) return;
    let v = Number(n);
    for (let p = 2; p <= v; p = p === 2 ? 3 : p + 2) {
      if (p * p > v) p = v;
      let e = 0;
      while (v % p === 0) {
        v /= p;
        e++;
      }
      if (e) out.set(p, (out.get(p) ?? 0) + (i === 0 ? e : -e));
    }
  }
  return out;
}
function exactValue(input: Formula) {
  const primes = new Set<number>();
  let hasRadical = false;
  function collect(f: Formula) {
    if (typeof f !== "object" || !Array.isArray(f)) return;
    if (degree(f)) {
      hasRadical = true;
      const c = scalar(f[1]);
      if (c) for (const p of factors(c)?.keys() ?? []) primes.add(p);
    }
    f.slice(1).forEach(collect);
  }
  collect(input);
  if (!hasRadical || primes.size > 12) return;
  const ps = [...primes].sort((a, b) => a - b),
    R = new SparseRing(ps.length ? ps.map((p) => "r" + p) : ["unused"], "lex");
  const generators = ps.map((p) => R.generator("r" + p));
  const scalarQ = (p: SparsePolynomial) =>
    !p.terms.length
      ? zero
      : p.terms.length === 1 && p.terms[0][0].every((e) => e === 0)
        ? p.terms[0][1]
        : undefined;
  const reduce = (p: SparsePolynomial) =>
    R.fromTerms(
      p.terms.map(([v, c]) => [
        v.map((e) => e % 6),
        format(
          v.reduce(
            (a, e, i) =>
              e < 6
                ? a
                : times(a, [BigInt(ps[i]) ** BigInt(Math.floor(e / 6)), 1n]),
            c,
          ),
        ),
      ]),
    );
  function read(f: Formula): SparsePolynomial | undefined {
    const c = scalar(f);
    if (c) return R.constant(format(c));
    if (typeof f !== "object" || !Array.isArray(f)) return;
    const k = degree(f);
    if (k) {
      const v = scalar(f[1]);
      if (!v || v[0] < 0n) return;
      if (!v[0]) return R.constant(0);
      const powers = factors(v);
      if (!powers) return;
      let result = R.constant(1);
      for (const [p, e] of powers) {
        const index = ps.indexOf(p);
        if (index < 0) return;
        const exponent = e * (6 / k),
          whole = Math.floor(exponent / 6),
          r = exponent - 6 * whole;
        result = result
          .mul(generators[index].pow(r))
          .scale(
            whole < 0
              ? rational(1n, BigInt(p) ** BigInt(-whole))
              : [BigInt(p) ** BigInt(whole), 1n],
          );
      }
      return result;
    }
    const a = read(f[1]);
    if (!a) return;
    if (f[0] === "Negate" && f.length === 2) return a.scale([-1n, 1n]);
    if (f.length !== 3) return;
    if (
      f[0] === "Power" &&
      typeof f[2] === "number" &&
      Number.isInteger(f[2]) &&
      f[2] > 0 &&
      f[2] <= 12
    )
      return reduce(a.pow(f[2]));
    const b = read(f[2]);
    if (!b) return;
    if (f[0] === "Add") return a.add(b);
    if (f[0] === "Subtract") return a.sub(b);
    if (f[0] === "Multiply") return reduce(a.mul(b));
    const divisor = scalarQ(b);
    if (f[0] === "Divide" && divisor?.[0])
      return a.scale(rational(divisor[1], divisor[0]));
  }
  const ordinary = read(input),
    q = ordinary && scalarQ(ordinary);
  if (q)
    return {
      q,
      artifact: { radicands: ps, commonRootDegree: 6, reduced: format(q) },
    };
  // Isolate one nested principal root in an additive identity. Exact powers
  // establish its magnitude; a rational lower bound selects the real branch.
  const terms: { f: Formula; sign: 1 | -1 }[] = [];
  function flatten(f: Formula, sg: 1 | -1) {
    const other = sg === 1 ? -1 : 1;
    if (node(f, "Add", 2) || node(f, "Subtract", 2)) {
      flatten(f[1], sg);
      flatten(f[2], f[0] === "Add" ? sg : other);
    } else if (node(f, "Negate", 1)) flatten(f[1], other);
    else terms.push({ f, sign: sg });
  }
  flatten(input, 1);
  const pos = terms.findIndex(
    ({ f }) => degree(f) && typeof f === "object" && !scalar(f[1]),
  );
  if (pos < 0) return;
  const root = terms[pos];
  if (typeof root.f !== "object") return;
  const k = degree(root.f)!,
    radicand = read(root.f[1]);
  if (!radicand) return;
  let rhs = R.constant(0);
  for (const [i, term] of terms.entries())
    if (i !== pos) {
      const value = read(term.f);
      if (!value) return;
      rhs = rhs.add(value.scale([BigInt(-term.sign * root.sign), 1n]));
    }
  if (!reduce(rhs.pow(k)).equals(radicand)) return;
  const scale = 1n << 64n,
    bounds = ps.map((p) => nthRoot(BigInt(p) * scale ** 6n, 6));
  let lower = zero;
  for (const [v, c] of rhs.terms) {
    let bound = c;
    for (const [i, e] of v.entries())
      if (e)
        bound = times(
          bound,
          rational(
            (bounds[i] + (c[0] < 0n ? 1n : 0n)) ** BigInt(e),
            scale ** BigInt(e),
          ),
        );
    lower = plus(lower, bound);
  }
  if (lower[0] < 0n) return;
  return {
    q: zero,
    artifact: {
      radicands: ps,
      commonRootDegree: 6,
      nestedRootDegree: k,
      poweredResidual: 0,
      principalRootLowerBound: format(lower),
    },
  };
}
export function radicalIdentity(source: Record<string, unknown>) {
  if (Object.keys(source).some((k) => k !== "command")) return;
  const cmd = translate(source.command);
  if (!node(cmd, "Simplify", 1)) return;
  let result;
  try {
    result = exactValue(cmd[1]);
  } catch (e) {
    if (e instanceof RangeError) return;
    throw e;
  }
  if (!result) return;
  const { q, artifact } = result;
  return rationalResult(
    q,
    "Positive prime radicals are represented by their real sixth roots. Exact rational reduction of their powers establishes the value. For a nested radical, reconstruction by powering and a rational sign bound identify the principal root.",
    artifact,
  );
}
