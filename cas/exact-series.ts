// Closed real series. The finite prefix is subtracted from the verified
// full sum before comparing the submitted value in an exact polynomial ring.
import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { numberValue, type Formula } from "./logarithmic.ts";
import {
  rational,
  plus,
  times,
  format,
  zero,
  one,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const square = (a: Formula): Formula => ["Power", a, 2];
const opposite = ([a, b]: Rational): Rational => [-a, b];
function number(f: Formula): Rational | undefined {
  if (typeof f === "number" && Number.isSafeInteger(f)) return [BigInt(f), 1n];
  if (
    node(f, "Divide", 2) &&
    typeof f[1] === "number" &&
    typeof f[2] === "number" &&
    Number.isSafeInteger(f[1]) &&
    Number.isSafeInteger(f[2]) &&
    f[2] !== 0
  )
    return rational(BigInt(f[1]), BigInt(f[2]));
}
const power = (q: Rational, n: number): Rational => [
  q[0] ** BigInt(n),
  q[1] ** BigInt(n),
];
type SeriesIdentity = {
  first: number;
  total: Formula;
  term: (n: number) => Rational;
  atoms?: Formula[];
  aliases?: [Formula, Formula][];
  reason: string;
  artifact: Record<string, unknown>;
};
function harmonic(f: Formula, n: string): SeriesIdentity | undefined {
  if (
    !node(f, "Divide", 2) ||
    !same(f[2], square(n)) ||
    !node(f[1], "Sum", 2) ||
    !node(f[1][2], "Tuple", 3)
  )
    return;
  const [, k, s, hi] = f[1][2];
  if (
    typeof k !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(k) ||
    k === n ||
    s !== 1 ||
    !same(f[1][1], ["Divide", 1, k])
  )
    return;
  const diagonal = hi === n;
  if (!diagonal && !same(hi, ["Subtract", n, 1])) return;
  const z: Formula = ["Zeta", 3];
  return {
    first: 1,
    total: mul(diagonal ? 2 : 1, z),
    atoms: [z],
    term: (j) => {
      let h = zero;
      for (let k = 1; k <= j - (diagonal ? 0 : 1); k++)
        h = plus(h, rational(1n, BigInt(k)));
      return times(h, rational(1n, BigInt(j) ** 2n));
    },
    reason:
      "The Cauchy product for log²(1−t)/2 has coefficient H_(n−1)/n. Integrate after division by t on (0,1). Substitution u=1−t and the geometric series give half the sum of the moments ∫u^j log²(u) du = 2/(j+1)³. Nonnegativity permits both interchanges. The diagonal contributes a further ζ(3) when present.",
    artifact: {
      identity: "Euler harmonic sum",
      diagonal,
      convergence: "absolute by the nonnegative integral identity",
    },
  };
}
function beta(f: Formula, n: string): SeriesIdentity | undefined {
  if (
    !node(f, "Divide", 2) ||
    !same(f[1], ["Power", -1, n]) ||
    !node(f[2], "Power", 2)
  )
    return;
  const [, base, order] = f[2];
  if (
    typeof order !== "number" ||
    !Number.isSafeInteger(order) ||
    order < 3 ||
    order > 21 ||
    order % 2 === 0
  )
    return;
  const R = new SparseRing([n], "lex");
  if (
    !expand(R, base)?.equals(R.generator(n).scale([2n, 1n]).add(R.constant(1)))
  )
    return;
  // Σ sin(jπt)/j^s = π^s P_s(t). P_{s+2}'' = −P_s, P_{s+2}(0)=P_{s+2}(1)=0.
  let polynomial: Rational[] = [rational(1n, 2n), rational(-1n, 2n)];
  for (let s = 1; s < order; s += 2) {
    const integral = polynomial.map((c, j) =>
      times(c, rational(-1n, BigInt((j + 1) * (j + 2)))),
    );
    polynomial = [zero, opposite(integral.reduce(plus, zero)), ...integral];
  }
  const value = polynomial.reduceRight(
    (s, c) => plus(times(s, [1n, 2n]), c),
    zero,
  );
  return {
    first: 0,
    total: mul(numberValue(value), ["Power", "Pi", order]),
    term: (j) => rational(j % 2 ? -1n : 1n, BigInt(2 * j + 1) ** BigInt(order)),
    reason:
      "Start with the Fourier sine sum (π−x)/2 on 0<x<π. Two integrations with zero endpoint values raise the denominator exponent by two. Abel damping justifies the first integration, and the series of order at least three converge absolutely. At x=π/2 only odd indices survive with alternating signs.",
    artifact: {
      order,
      scaledFourierPolynomial: polynomial.map(format),
      evaluation: "1/2",
      convergence: "absolute by comparison with n^(−s)",
    },
  };
}
function central(f: Formula, n: string): SeriesIdentity | undefined {
  if (!node(f, "Divide", 2) || !node(f[2], "Multiply", 2)) return;
  const pair = f[2],
    choose = same(pair[1], square(n))
      ? pair[2]
      : same(pair[2], square(n))
        ? pair[1]
        : undefined;
  if (!node(choose, "Binomial", 2) || choose[2] !== n) return;
  const R = new SparseRing([n], "lex");
  if (!expand(R, choose[1])?.equals(R.generator(n).scale([2n, 1n]))) return;
  const t =
    f[1] === 1
      ? one
      : node(f[1], "Power", 2) && f[1][2] === n
        ? number(f[1][1])
        : undefined;
  if (!t || t[0] < -4n * t[1] || t[0] > 4n * t[1]) return;
  let total: Formula,
    atoms: Formula[] = [],
    aliases: [Formula, Formula][] = [];
  const divisor =
    t[1] === 1n
      ? ({ 1: 6, 2: 4, 3: 3, 4: 2 } as Record<string, number>)[String(t[0])]
      : undefined;
  if (t[0] === 0n) total = 0;
  else if (divisor) {
    total = mul(numberValue(rational(2n, BigInt(divisor) ** 2n)), square("Pi"));
    const angle: Formula = ["Divide", "Pi", divisor];
    aliases.push([["Arcsin", ["Divide", ["Sqrt", numberValue(t)], 2]], angle]);
    if (t[0] === 1n || t[0] === 4n)
      aliases.push([["Arcsin", t[0] === 1n ? ["Divide", 1, 2] : 1], angle]);
  } else {
    const z: Formula = [
      "Divide",
      ["Sqrt", numberValue(t[0] < 0n ? opposite(t) : t)],
      2,
    ];
    const angle: Formula =
      t[0] > 0n
        ? ["Arcsin", z]
        : ["Ln", ["Add", z, ["Sqrt", ["Add", 1, square(z)]]]];
    atoms = [angle];
    total = mul(t[0] > 0n ? 2 : -2, square(angle));
  }
  return {
    first: 1,
    total,
    atoms,
    aliases,
    term: (j) => {
      let B = 1n;
      for (let k = 1; k <= j; k++) B = (B * BigInt(j + k)) / BigInt(k);
      return times(power(t, j), rational(1n, BigInt(j) ** 2n * B));
    },
    reason:
      "The Taylor coefficients of 2 asin(z)² follow from (1−z²)y″−zy′=4 and zero initial data. At z²=t/4 these are t^n/(n² binom(2n,n)). The positive endpoint follows by monotone convergence and continuity, giving absolute convergence also at the negative endpoint. For t<0 the imaginary-argument identity gives −2 asinh(√(−t)/2)².",
    artifact: {
      argument: format(t),
      coefficientRatio: "t n²/[2(n+1)(2n+1)]",
      convergence: "absolute for |t|≤4",
    },
  };
}
function dilogarithm(f: Formula, n: string): SeriesIdentity | undefined {
  if (
    !node(f, "Divide", 2) ||
    !same(f[2], square(n)) ||
    !node(f[1], "Power", 2) ||
    f[1][2] !== n
  )
    return;
  const q = number(f[1][1]);
  if (!q || q[0] < -q[1] || q[0] > q[1]) return;
  const log2: Formula = ["Ln", 2],
    li: Formula = ["PolyLog", 2, numberValue(q)];
  const half = q[0] * 2n === q[1];
  const total: Formula = half
    ? ["Subtract", ["Divide", square("Pi"), 12], ["Divide", square(log2), 2]]
    : q[0] === 0n
      ? 0
      : q[0] === q[1]
        ? ["Divide", square("Pi"), 6]
        : q[0] === -q[1]
          ? ["Divide", square("Pi"), -12]
          : li;
  return {
    first: 1,
    total,
    atoms: [log2, li],
    aliases: same(total, li) ? [] : [[li, total]],
    term: (j) => times(power(q, j), rational(1n, BigInt(j) ** 2n)),
    reason:
      "The series converges absolutely for |q|≤1 and integrates the geometric logarithm series to Li₂(q). At one half, differentiation of the reflection identity cancels the two logarithmic derivatives; the endpoint constant is ζ(2)=π²/6. At −1, separating even and odd terms gives −ζ(2)/2.",
    artifact: {
      argument: format(q),
      reflectionAtHalf: half,
      convergence: "absolute by comparison with Σ1/n²",
      identity: "https://dlmf.nist.gov/25.12.E6",
    },
  };
}
export function exactSeries(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "premises", "domains"].includes(k),
    ) ||
    (source.domains !== undefined && !same(source.domains, {})) ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Sum", 2) || !node(cmd[2], "Tuple", 3)) return;
  const [, n, start, end] = cmd[2];
  if (
    typeof n !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(n) ||
    end !== "PositiveInfinity" ||
    typeof start !== "number" ||
    !Number.isSafeInteger(start) ||
    start < 0 ||
    start > 128
  )
    return;
  let f = cmd[1],
    scale = one;
  if (node(f, "Negate", 1)) {
    scale = [-1n, 1n];
    f = f[1];
  }
  if (node(f, "Multiply", 2)) {
    const left = number(f[1]),
      right = number(f[2]);
    if (left) {
      scale = times(scale, left);
      f = f[2];
    } else if (right) {
      scale = times(scale, right);
      f = f[1];
    }
  }
  const identity =
    harmonic(f, n) ?? beta(f, n) ?? central(f, n) ?? dilogarithm(f, n);
  if (!identity || start < identity.first) return;
  let prefix = zero;
  for (let j = identity.first; j < start; j++)
    prefix = plus(prefix, identity.term(j));
  const value = mul(
    numberValue(scale),
    prefix[0]
      ? ["Subtract", identity.total, numberValue(prefix)]
      : identity.total,
  );
  const replacements = new Map([
    ['"Pi"', "Pi"],
    ...(identity.atoms ?? []).map((atom, i): [string, string] => [
      JSON.stringify(atom),
      "Atom" + i,
    ]),
  ]);
  const ring = new SparseRing([...replacements.values()], "lex");
  function reduceAliases(v: Formula): Formula {
    const alias = identity?.aliases?.find(([f]) => same(f, v));
    if (alias) return alias[1];
    return typeof v === "object" && Array.isArray(v)
      ? [v[0], ...v.slice(1).map(reduceAliases)]
      : v;
  }
  const read = (v: Formula) =>
    expand(ring, renameAtoms(reduceAliases(translate(v)), replacements));
  const expected = read(value);
  if (!expected) return;
  function assess(v: Formula): Verdict {
    if (!read(v)?.equals(expected!))
      return {
        status: "unchecked",
        reason:
          "The candidate has an open equality obligation against the exact series limit.",
        open: ["series_limit_value"],
      };
    return {
      status: "proven",
      reason: identity!.reason,
      artifact: {
        ...identity!.artifact,
        start,
        prefix: format(prefix),
        multiplier: format(scale),
      },
    };
  }
  return { value, assess };
}
