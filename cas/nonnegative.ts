import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { type Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  times,
  plus,
  rational,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
type WeightedSquare = { weight: Rational; root: SparsePolynomial };
const squareMonomial = ([exps, c]: readonly [readonly number[], Rational]) =>
  c[0] > 0n && exps.every((e) => e % 2 === 0);
function sos(p: SparsePolynomial) {
  const R = p.ring;
  let rest = p;
  const squares: WeightedSquare[] = [];
  // Extract weighted binomial squares from two positive even monomials and
  // their cross term. Cap the weight at the available second diagonal.
  while (rest.terms.some((t) => !squareMonomial(t))) {
    let found = false;
    const diagonal = rest.terms.filter(squareMonomial);
    outer: for (let i = 0; i < diagonal.length; i++)
      for (let j = i + 1; j < diagonal.length; j++) {
        const [l, a] = diagonal[i],
          [r, b] = diagonal[j];
        const cross = rest.terms.find(([e]) =>
          e.every((k, h) => 2 * k === l[h] + r[h]),
        );
        if (!cross) continue;
        const t = times(cross[1], rational(a[1], 2n * a[0])),
          used = times(a, times(t, t));
        if (plus(b, [-used[0], used[1]])[0] < 0n) continue;
        const root = R.fromTerms([
          [l.map((k) => k / 2), 1],
          [r.map((k) => k / 2), format(t)],
        ]);
        squares.push({ weight: a, root });
        rest = rest.sub(root.pow(2).scale(a));
        found = true;
        break outer;
      }
    if (!found) return;
  }
  for (const [e, c] of rest.terms)
    squares.push({ weight: c, root: R.fromTerms([[e.map((k) => k / 2), 1]]) });
  const reconstruction = squares.reduce(
    (sum, t) => sum.add(t.root.pow(2).scale(t.weight)),
    R.constant(0),
  );
  if (!p.equals(reconstruction) || squares.some((t) => t.weight[0] <= 0n))
    return;
  return {
    method: "sum_of_squares",
    squares: squares.map((t) => ({
      positiveWeight: format(t.weight),
      squareRoot: t.root.toJSON(),
    })),
    residual: 0,
  };
}
function threeTermBound(p: SparsePolynomial) {
  const negative = p.terms.filter(([, c]) => c[0] < 0n);
  if (negative.length !== 1) return;
  const [[exps, c]] = negative,
    positive = p.terms.filter(squareMonomial);
  if (positive.length !== p.terms.length - 1 || positive.length > 64) return;
  const magnitude: Rational = [-c[0], c[1]],
    targetCube = times(magnitude, times(magnitude, magnitude));
  for (let i = 0; i < positive.length; i++)
    for (let j = i + 1; j < positive.length; j++)
      for (let k = j + 1; k < positive.length; k++) {
        const group = [positive[i], positive[j], positive[k]];
        if (
          !exps.every(
            (e, n) => group.reduce((sum, [g]) => sum + g[n], 0) === 3 * e,
          )
        )
          continue;
        const bound = group.reduce((q, [, s]) => times(q, s), [
          27n,
          1n,
        ] as Rational);
        if (plus(bound, [-targetCube[0], targetCube[1]])[0] < 0n) continue;
        const term = ([g, s]: (typeof positive)[number]) => ({
          powers: g,
          coefficient: format(s),
        });
        return {
          method: "three_term_am_gm",
          nonnegativeSummands: group.map(term),
          boundedMonomial: term(negative[0]),
          cubeOfAmGmCoefficient: format(bound),
          cubeOfRequiredCoefficient: format(targetCube),
          remainingNonnegativeTerms: positive
            .filter((_, index) => ![i, j, k].includes(index))
            .map(term),
        };
      }
}
export function nonnegativePolynomial(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "requiredForm"].includes(k),
    ) ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.requiredForm !== undefined &&
      ![
        "nonnegativity proof",
        "nonnegativity proof by sums of squares",
      ].includes(source.requiredForm as string))
  )
    return;
  let f = translate(source.command);
  const names: string[] = [];
  while (node(f, "ForAll", 2)) {
    const binder = f[1];
    if (
      !node(binder, "Element", 2) ||
      binder[2] !== "RealNumbers" ||
      typeof binder[1] !== "string" ||
      !/^[a-z][a-z0-9]*$/.test(binder[1]) ||
      names.includes(binder[1])
    )
      return;
    names.push(binder[1]);
    f = f[2];
  }
  if (!names.length || names.length > 8 || !node(f, "GreaterEqual", 2)) return;
  const domains = source.domains;
  if (
    domains !== undefined &&
    (!domains ||
      typeof domains !== "object" ||
      Array.isArray(domains) ||
      Object.entries(domains).some(
        ([x, v]) => !names.includes(x) || v !== "real",
      ))
  )
    return;
  const R = new SparseRing(names, "lex"),
    p = expand(R, ["Subtract", f[1], f[2]]);
  if (!p || p.terms.length > 64) return;
  const proof =
    sos(p) ??
    (source.requiredForm !== "nonnegativity proof by sums of squares"
      ? threeTermBound(p)
      : undefined);
  if (!proof) return;
  function assess(raw: unknown): Verdict {
    if (raw !== "True" && raw !== true)
      return {
        status: "unchecked",
        reason:
          "The submitted answer leaves the proven universal inequality unresolved.",
        open: ["universal_nonnegativity"],
      };
    return {
      status: "proven",
      reason:
        proof!.method === "sum_of_squares"
          ? "Expanding the supplied squares with their positive rational weights reconstructs the original polynomial exactly. Each square is nonnegative on the declared real domain."
          : "Three nonnegative even monomials dominate three times their geometric mean. The exponent sums agree with three times the target exponents, and the exact cubed coefficient bound dominates its absolute magnitude. All remaining monomials are nonnegative.",
      artifact: { variables: names, ...proof },
    };
  }
  return {
    value: "True",
    assess,
    domains: Object.fromEntries(names.map((x) => [x, "real"])),
  };
}
