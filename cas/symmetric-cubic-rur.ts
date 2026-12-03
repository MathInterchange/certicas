import {
  gcdPoly,
  inverseMod,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { parse } from "../prototypes/guided-integration/notation.ts";
import {
  add,
  multiply,
  quotientRemainder,
  one,
  zero,
  rational,
  times,
  plus,
  format,
  type Rational,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { gcd } from "../prototypes/integer-factorization/math.ts";
import { realLifts } from "./real-root-isolation.ts";
import { solveRationalColumns } from "./rational-elimination.ts";
import type { Ideal } from "./groebner.ts";
import type { Verdict } from "./trace.ts";

const t: Polynomial = [zero, one],
  z: Polynomial = [zero];
const negate = (c: Rational): Rational => [-c[0], c[1]];
const inv = ([n, d]: Rational) => rational(d, n);
const cp = (n: number): Rational => [BigInt(n), 1n];
const scale = (p: Polynomial, c: Rational) =>
  c[0] ? p.map((v) => times(v, c)) : z;
const sub = (a: Polynomial, b: Polynomial) => add(a, scale(b, [-1n, 1n]));
const rem = (p: Polynomial, q: Polynomial) => quotientRemainder(p, q).remainder;
const isZero = (p: Polynomial) => p.length === 1 && !p[0][0];
const monic = (p: Polynomial) => scale(p, inv(p.at(-1)!));
const derivative = (p: Polynomial) =>
  p.slice(1).map((v, i) => times(v, cp(i + 1)));
function removeLinear(p: Polynomial, r: Rational) {
  const divisor = [negate(r), one];
  while (p.length > 1) {
    const { quotient: q, remainder: v } = quotientRemainder(p, divisor);
    if (!isZero(v)) break;
    p = q;
  }
  return p;
}
function squarefree(p: Polynomial) {
  return monic(quotientRemainder(p, gcdPoly(p, derivative(p))).quotient);
}

function coefficientsOfSystem(ideal: Ideal) {
  const xs = ideal.variables;
  if (
    ideal.characteristic !== 0 ||
    xs.length < 3 ||
    xs.length > 5 ||
    ideal.polynomials.length !== xs.length
  )
    return;
  const ring = new SparseRing(xs, "lex"),
    gens = xs.map((x) => ring.generator(x));
  let d: Rational | undefined, e: Rational | undefined;
  for (const [i, s] of ideal.polynomials.entries()) {
    const p = expand(ring, translate(parse(s, xs)));
    if (!p) return;
    let cubic = ring.constant(0);
    for (const [j, g] of gens.entries())
      if (i !== j) cubic = cubic.add(gens[i].mul(g.pow(2)));
    const a = p.terms.find(([v]) => v.join() === cubic.terms[0][0].join())?.[1];
    const b = p.terms.find(
      ([v]) => v.join() === gens[i].terms[0][0].join(),
    )?.[1];
    const c = p.terms.find(([v]) => v.every((i) => i === 0))?.[1];
    if (
      !a ||
      !b ||
      !c ||
      !cubic
        .scale(a)
        .add(gens[i].scale(b))
        .add(ring.constant(format(c)))
        .equals(p)
    )
      return;
    const di = times(negate(b), inv(a)),
      ei = times(c, inv(a));
    if ((d && format(d) !== format(di)) || (e && format(e) !== format(ei)))
      return;
    d = di;
    e = ei;
  }
  if (d && e) return { d, e };
}
type Branch = { partition: number[]; q: Polynomial; coords: Polynomial[] };
function branches(n: number, d: Rational, e: Rational) {
  const out: Branch[] = [];
  function visit(ids: number[], largest: number) {
    if (ids.length < n) {
      for (let j = 0; j <= Math.min(2, largest + 1); j++)
        visit([...ids, j], Math.max(largest, j));
      return;
    }
    if (largest === 0) {
      out.push({
        partition: ids,
        q: squarefree([e, negate(d), zero, cp(n - 1)]),
        coords: ids.map(() => t),
      });
      return;
    }
    const [m, b, l] = [0, 1, 2].map((j) => ids.filter((v) => v === j).length);
    const K = [cp(m + l - 1), cp(2 * l - 1), cp(b + l - 1)],
      R = [zero, one, one];
    // a^2 K=d and a^3 r(1+r)=-e, where b/a=r and c=-(a+b).
    let q = sub(
      scale(multiply(multiply(K, K), K), times(e, e)),
      scale(multiply(R, R), times(times(d, d), d)),
    );
    if (isZero(q)) throw RangeError("Positive-dimensional ratio branch");
    for (const r of l
      ? [zero, cp(-1), one, cp(-2), rational(-1n, 2n)]
      : [zero, cp(-1), one])
      q = removeLinear(q, r);
    if (q.length <= 1) return;
    q = squarefree(q);
    const a = rem(
      scale(multiply(K, inverseMod(R, q)), times(negate(e), inv(d))),
      q,
    );
    const v = rem(multiply(t, a), q),
      c = scale(add(a, v), cp(-1));
    out.push({ partition: ids, q, coords: ids.map((j) => [a, v, c][j]) });
  }
  visit([0], 0);
  return out;
}
function localForm(b: Branch, weights: number[]) {
  const dim = b.q.length - 1,
    form = b.coords.reduce((s, p, j) => add(s, scale(p, cp(weights[j]))), z);
  const powers: Polynomial[] = [[one]];
  for (let j = 1; j <= dim; j++)
    powers.push(rem(multiply(powers[j - 1], form), b.q));
  const rows = Array.from({ length: dim }, (_, i) =>
    [...powers, ...b.coords].map((p) => p[i] ?? zero),
  );
  const sol = solveRationalColumns(rows, dim);
  if (!sol) return;
  const [last, ...maps] = sol;
  const phi = add([...last.map(negate), one], z);
  // Evaluate every linear system result in the original ratio quotient.
  function correct(coeff: Polynomial, target: Polynomial) {
    const q = coeff.reduce((s, c, i) => add(s, scale(powers[i], c)), z);
    return isZero(sub(q, target));
  }
  if (!correct(phi, z) || maps.some((map, i) => !correct(map, b.coords[i])))
    return;
  return { phi, maps };
}
function lcm(a: bigint, b: bigint) {
  return (a / gcd(a, b)) * b;
}
function product(a: bigint[], b: bigint[]) {
  const out = Array<bigint>(a.length + b.length - 1).fill(0n);
  for (const [i, c] of a.entries())
    if (c) for (const [j, d] of b.entries()) if (d) out[i + j] += c * d;
  return out;
}
function combine(
  parts: NonNullable<ReturnType<typeof localForm>>[],
  vars: number,
) {
  // With F=prod f_i and D=F', P_j=Σ (F/f_i) (f_i' p_ij mod f_i)
  // lifts every coordinate simultaneously without a large rational CRT solve.
  const local = parts.map(({ phi, maps }) => {
    const den = phi.reduce((s, c) => lcm(s, c[1]), 1n);
    const f = phi.map(([a, b]) => a * (den / b));
    const der = scale(derivative(phi), [den, 1n]);
    return { f, nums: maps.map((p) => rem(multiply(der, p), phi)) };
  });
  const denominator = local.reduce(
    (s, v) => v.nums.flat().reduce((s, c) => lcm(s, c[1]), s),
    1n,
  );
  const prefixes = [[1n]],
    suffixes: bigint[][] = Array(local.length + 1);
  suffixes[local.length] = [1n];
  for (const p of local) prefixes.push(product(prefixes.at(-1)!, p.f));
  for (let i = local.length - 1; i >= 0; i--)
    suffixes[i] = product(local[i].f, suffixes[i + 1]);
  const elim = prefixes.at(-1)!;
  const numerators = Array.from({ length: vars }, () =>
    Array<bigint>(elim.length - 1).fill(0n),
  );
  for (const [i, p] of local.entries()) {
    const cofactor = product(prefixes[i], suffixes[i + 1]);
    for (const [j, num] of p.nums.entries()) {
      const terms = product(
        cofactor,
        num.map(([a, b]) => a * (denominator / b)),
      );
      terms.forEach((v, k) => (numerators[j][k] += v));
    }
  }
  return {
    elim: elim.map(String),
    denom: elim.slice(1).map((v, i) => String(denominator * BigInt(i + 1) * v)),
    param: numerators.map((p) => p.map(String)),
  };
}
function separatedParts(bs: Branch[], weights: number[]) {
  const parts: NonNullable<ReturnType<typeof localForm>>[] = [];
  for (const b of bs) {
    const f = localForm(b, weights);
    if (!f || parts.some((p) => gcdPoly(p.phi, f.phi).length > 1)) return;
    parts.push(f);
  }
  return parts;
}
function integerVector(raw: unknown, maxLength: number) {
  if (
    !Array.isArray(raw) ||
    !raw.length ||
    raw.length > maxLength ||
    !raw.every((c) => typeof c === "string" && /^-?\d{1,4096}$/.test(c))
  )
    return;
  return raw.map(BigInt);
}
function clear(p: Polynomial) {
  const den = p.reduce((s, [, b]) => lcm(s, b), 1n);
  return { den, nums: p.map(([a, b]) => a * (den / b)) };
}
// Horner reduction over Q, maintaining a common positive denominator as an
// integer power of the leading coefficient. Only zero of the residue matters.
function divisible(p: bigint[], f: bigint[]) {
  const d = f.length - 1,
    lead = f[d];
  let den = 1n;
  const r: bigint[] = Array(d).fill(0n);
  for (let i = p.length - 1; i >= 0; i--) {
    const top = r[d - 1];
    den *= lead;
    for (let j = d - 1; j > 0; j--) r[j] = lead * r[j - 1] - top * f[j];
    r[0] = p[i] * den - top * f[0];
  }
  return r.every((c) => c === 0n);
}
function verifyGlobal(
  v: Record<string, unknown>,
  parts: NonNullable<ReturnType<typeof separatedParts>>,
  vars: number,
) {
  const degree = parts.reduce((s, p) => s + p.phi.length - 1, 0);
  const f = integerVector(v.elim, degree + 1),
    den = integerVector(v.denom, degree);
  if (
    !f ||
    f.length !== degree + 1 ||
    !f[degree] ||
    !den ||
    den.length !== degree ||
    !den[degree - 1] ||
    !Array.isArray(v.param) ||
    v.param.length !== vars
  )
    return;
  const nums = v.param.map((p) => integerVector(p, degree));
  if (nums.some((p) => !p)) return;
  // A nonzero multiple of F' is coprime to this squarefree eliminant.
  if (
    den.some(
      (c, j) =>
        c * BigInt(degree) * f[degree] !==
        BigInt(j + 1) * f[j + 1] * den[degree - 1],
    )
  )
    return;
  for (const { phi, maps } of parts) {
    const divisor = clear(phi).nums;
    if (!divisible(f, divisor)) return;
    for (const [j, p] of maps.entries()) {
      const lift = clear(p),
        delta = product(den, lift.nums);
      nums[j]!.forEach((a, i) => (delta[i] = (delta[i] ?? 0n) - a * lift.den));
      if (!divisible(delta, divisor)) return;
    }
  }
  return degree;
}
function satisfiesEquations(b: Branch, d: Rational, e: Rational) {
  const squares = b.coords.map((p) => rem(multiply(p, p), b.q));
  const coefficient = sub(squares.reduce(add, z), [d]);
  return b.coords.every((x, j) =>
    isZero(rem(add(multiply(x, sub(coefficient, squares[j])), [e]), b.q)),
  );
}
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
function prepare(ideal: Ideal) {
  const parameters = coefficientsOfSystem(ideal);
  if (!parameters) return;
  const xs = ideal.variables,
    { d, e } = parameters,
    bs = branches(xs.length, d, e);
  let aux = "t";
  while (xs.includes(aux)) aux += "t";
  const vars = [...xs, aux];
  const lifts = bs.map((b) =>
    realLifts(
      b.q.map(format),
      b.coords.map((p) => p.map(format)),
      224,
    ),
  );
  function propose() {
    for (const base of [2, 3, 5, 7]) {
      const weights = xs.map((_, j) => base ** j),
        parts = separatedParts(bs, weights);
      if (!parts) continue;
      const rur = combine(parts, weights.length);
      const real = lifts.map((l) => l.propose());
      return {
        value: {
          vars,
          linear_form: [...weights, 1],
          ...rur,
          ratioIntervals: real.map((v) => v.realIntervals),
          solutions: real.flatMap((v) => v.solutions),
        },
      };
    }
    return {
      unsupported:
        "No separating weight vector in the bounded cubic partitions",
    };
  }
  function assess(raw: unknown): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The separating form, global coordinate maps and real lifts must cover every equality partition.",
      open: ["complete_cubic_partition_rur"],
    };
    if (!raw || typeof raw !== "object") return open;
    const v = raw as Record<string, unknown>,
      w = v.linear_form;
    if (
      Object.keys(v).some(
        (k) =>
          ![
            "vars",
            "linear_form",
            "elim",
            "denom",
            "param",
            "ratioIntervals",
            "solutions",
          ].includes(k),
      ) ||
      !same(v.vars, vars) ||
      !Array.isArray(w) ||
      w.length !== vars.length ||
      w.at(-1) !== 1 ||
      !w.every((c) => Number.isSafeInteger(c) && Math.abs(c) <= 65536) ||
      !Array.isArray(v.ratioIntervals) ||
      v.ratioIntervals.length !== bs.length ||
      !Array.isArray(v.solutions)
    )
      return open;
    try {
      if (!bs.every((b) => satisfiesEquations(b, d, e))) return open;
      const parts = separatedParts(bs, w.slice(0, -1));
      const degree = parts && verifyGlobal(v, parts, xs.length);
      if (!degree) return open;
      let j = 0;
      for (const [i, study] of lifts.entries()) {
        const ranges = v.ratioIntervals[i];
        if (
          !Array.isArray(ranges) ||
          !study.check(ranges, v.solutions.slice(j, j + ranges.length))
        )
          return open;
        j += ranges.length;
      }
      if (j !== v.solutions.length) return open;
      return {
        status: "proven",
        reason:
          "Every coordinate solves the same depressed cubic. Ordered equality partitions exhaust the one-, two- and three-value possibilities. Each squarefree ratio equation is equivalent on its guarded branch. Exact quotient identities give a separating parameter on each branch and pairwise coprimality separates different branches. The global derivative denominator and lifted numerators reconstruct every coordinate. Sturm counts and directed bounds cover all real lifts.",
        artifact: {
          complexSolutions: degree,
          realSolutions: j,
          weights: w.slice(0, -1),
          branchDegrees: bs.map((b) => ({
            partition: b.partition,
            degree: b.q.length - 1,
          })),
          cubic: { d: format(d), e: format(e) },
          coordinateAbsoluteErrorBound: "2^-223",
        },
      };
    } catch (error) {
      if (error instanceof RangeError || error instanceof TypeError)
        return open;
      throw error;
    }
  }
  return { propose, assess };
}

export function symmetricCubicRur(ideal: Ideal) {
  try {
    return prepare(ideal);
  } catch (e) {
    if (e instanceof RangeError || e instanceof SyntaxError) return;
    throw e;
  }
}
