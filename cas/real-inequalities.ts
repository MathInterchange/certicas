import {
  numberValue,
  splitRationalRoots,
  type Formula,
} from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  one,
  zero,
  plus,
  times,
  rational,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
type Interval = {
  left?: Rational;
  right?: Rational;
  leftClosed?: boolean;
  rightClosed?: boolean;
};
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const neg = ([n, d]: Rational): Rational => [-n, d];
const diff = (a: Rational, b: Rational) => plus(a, neg(b));
const cmp = (a: Rational, b: Rational) => {
  const n = diff(a, b)[0];
  return n < 0n ? -1 : n > 0n ? 1 : 0;
};
const distinct = (xs: Rational[]) =>
  [...new Map(xs.map((q) => [format(q), q])).values()].sort(cmp);
const midpoint = (a?: Rational, b?: Rational) =>
  a
    ? b
      ? times(plus(a, b), [1n, 2n])
      : plus(a, one)
    : b
      ? diff(b, one)
      : zero;
function member(v: Interval, t: Rational) {
  return (
    (!v.left || cmp(v.left, t) < 0 || (v.leftClosed && cmp(v.left, t) === 0)) &&
    (!v.right ||
      cmp(t, v.right) < 0 ||
      (v.rightClosed && cmp(v.right, t) === 0))
  );
}
function readIntervals(raw: Formula): Interval[] | undefined {
  if (raw === "EmptySet" || node(raw, "Set", 0)) return [];
  const terms = Array.isArray(raw) && raw[0] === "Union" ? raw.slice(1) : [raw],
    result: Interval[] = [];
  for (const t of terms) {
    if (!node(t, "Interval", 2)) return;
    const endpoints = t.slice(1).map((e) => (node(e, "Open", 1) ? e[1] : e));
    const l =
        endpoints[0] === "NegativeInfinity" ? undefined : scalar(endpoints[0]),
      r =
        endpoints[1] === "PositiveInfinity" ? undefined : scalar(endpoints[1]);
    if (
      (!l && endpoints[0] !== "NegativeInfinity") ||
      (!r && endpoints[1] !== "PositiveInfinity") ||
      (l && r && cmp(l, r) > 0)
    )
      return;
    result.push({
      left: l,
      right: r,
      leftClosed: !node(t[1], "Open", 1),
      rightClosed: !node(t[2], "Open", 1),
    });
  }
  return result;
}
function openSet(v: Interval[]): Formula {
  const terms: Formula[] = v.map((b) => [
    "Interval",
    ["Open", b.left ? numberValue(b.left) : "NegativeInfinity"],
    ["Open", b.right ? numberValue(b.right) : "PositiveInfinity"],
  ]);
  return terms.length === 0
    ? "EmptySet"
    : terms.length === 1
      ? terms[0]
      : ["Union", ...terms];
}
function polynomialSign(p: SparsePolynomial) {
  if (p.ring.variables.length !== 1) return;
  const degree = p.terms[0]?.[0][0] ?? 0;
  if (degree > 16) return;
  const cs: Rational[] = Array(degree + 1).fill(zero);
  for (const [[i], c] of p.terms) cs[i] = c;
  if (!degree)
    return {
      boxes: cs[0][0] < 0n ? [{}] : [],
      reason:
        "The constant polynomial has the same sign on the entire real line.",
      artifact: {
        coefficients: cs.map(format),
        orderedRoots: [],
        cellSigns: [cmp(cs[0], zero)],
      },
    };
  const { roots, rest } = splitRationalRoots(cs);
  if (rest.length !== 1) return;
  const boxes: Interval[] = [];
  const signs: number[] = [];
  for (let i = 0; i <= roots.length; i++) {
    const left = roots[i - 1],
      right = roots[i],
      pt = midpoint(left, right),
      y = cs.reduceRight((v, c) => plus(times(v, pt), c), zero);
    signs.push(cmp(y, zero));
    if (y[0] < 0n) boxes.push({ left, right });
  }
  return {
    boxes,
    reason:
      "Complete rational factorization isolates every real zero. Continuity fixes the sign on each complementary interval. Exact evaluation at one rational interior point determines that sign, and strict inequality excludes each root.",
    artifact: {
      coefficients: cs.map(format),
      orderedRoots: roots.map(format),
      cellSigns: signs,
    },
  };
}
function absoluteDistances(lhs: Formula, rhs: Formula, R: SparseRing) {
  if (!node(lhs, "Add", 2)) return;
  const k = scalar(rhs);
  if (!k) return;
  const points: Rational[] = [];
  for (const arg of lhs.slice(1)) {
    if (!node(arg, "Abs", 1)) return;
    const p = expand(R, arg[1]);
    if (!p || p.terms[0]?.[0][0] !== 1) return;
    const a = p.terms[0][1],
      b = p.terms[1]?.[1] ?? zero;
    if (a[1] !== 1n || (a[0] !== 1n && a[0] !== -1n)) return;
    points.push(times(neg(b), a));
  }
  const [a, b] = points.sort(cmp),
    s = plus(a, b);
  const boxes: Interval[] =
    cmp(k, diff(b, a)) > 0
      ? [
          {
            left: times(diff(s, k), [1n, 2n]),
            right: times(plus(s, k), [1n, 2n]),
          },
        ]
      : [];
  return {
    boxes,
    reason:
      "Between the two centers the sum of distances equals their separation. On the left and right tails it is affine with slopes −2 and 2. Solving these three real cases gives the indicated strict interval or the empty set.",
    artifact: { centers: points.map(format), threshold: format(k) },
  };
}
function positiveQuadratic(
  problem: Formula,
  lhs: Formula,
  rhs: Formula,
  R: SparseRing,
) {
  if (
    !node(lhs, "Discriminant", 2) ||
    rhs !== 0 ||
    !node(problem, "ForAll", 2) ||
    !node(problem[1], "Element", 2) ||
    !node(problem[2], "Greater", 2)
  )
    return;
  const [, p, x] = lhs,
    b = R.variables[0];
  if (
    typeof x !== "string" ||
    x === b ||
    !/^[a-z][a-z0-9]*$/.test(x) ||
    problem[1][1] !== x ||
    problem[1][2] !== "RealNumbers" ||
    problem[2][2] !== 0 ||
    JSON.stringify(p) !== JSON.stringify(problem[2][1])
  )
    return;
  const P = expand(new SparseRing([x, b], "lex"), p);
  if (P?.terms[0]?.[0][0] !== 2) return;
  const at = (k: number) =>
    R.fromTerms(
      P.terms.filter(([[i]]) => i === k).map(([[, j], q]) => [[j], format(q)]),
    );
  const A = at(2);
  if (A.terms.length !== 1 || A.terms[0][0][0] !== 0 || A.terms[0][1][0] <= 0n)
    return;
  const B = at(1),
    C = at(0),
    delta = B.mul(B).sub(A.mul(C).scale([4n, 1n]));
  const sign = polynomialSign(delta);
  if (!sign) return;
  return {
    ...sign,
    reason:
      "Completing the square gives minimum −Δ/(4A) for this quadratic on the whole real line, with A strictly positive. " +
      sign.reason,
    artifact: {
      ...sign.artifact,
      quantifiedVariable: x,
      positiveLeadingCoefficient: format(A.terms[0][1]),
    },
  };
}
function cubicHurwitz(problem: unknown, inequalities: Formula, R: SparseRing) {
  if (
    !problem ||
    typeof problem !== "object" ||
    Array.isArray(problem) ||
    !node(inequalities, "List", 2)
  )
    return;
  const req = problem as Record<string, unknown>,
    v = req.variable,
    k = R.variables[0];
  if (
    req.operation !== "hurwitz_region" ||
    req.parameter !== k ||
    typeof v !== "string" ||
    v === k ||
    !/^[a-z][a-z0-9]*$/.test(v) ||
    Object.keys(req).some(
      (h) => !["operation", "variable", "parameter", "polynomial"].includes(h),
    )
  )
    return;
  const P = expand(new SparseRing([v, k], "lex"), translate(req.polynomial));
  if (P?.terms[0]?.[0][0] !== 3) return;
  const at = (i: number) =>
    R.fromTerms(
      P.terms
        .filter(([[power]]) => power === i)
        .map(([[, j], c]) => [[j], format(c)]),
    );
  const A = at(3),
    B = at(2),
    C = at(1),
    D = at(0);
  const positiveConstant = (p: SparsePolynomial) =>
    p.terms.length === 1 && p.terms[0][0][0] === 0 && p.terms[0][1][0] > 0n;
  if (!positiveConstant(A) || !positiveConstant(B)) return;
  const determinant = B.mul(C).sub(A.mul(D)),
    conditions = [D, determinant];
  // Check the submitted Solve command against the actual characteristic
  // polynomial. A changed inequality must not reuse its stability receipt.
  const submitted = inequalities
    .slice(1)
    .map((g) =>
      node(g, "Greater", 2) ? expand(R, ["Subtract", g[1], g[2]]) : undefined,
    );
  if (
    ![
      [0, 1],
      [1, 0],
    ].some(
      ([a, b]) =>
        submitted[0]?.equals(conditions[a]) &&
        submitted[1]?.equals(conditions[b]),
    )
  )
    return;
  const first = polynomialSign(D.scale([-1n, 1n])),
    second = polynomialSign(determinant.scale([-1n, 1n]));
  if (!first || !second) return;
  const groups: Interval[][] = [first.boxes, second.boxes],
    boxes: Interval[] = [];
  const ends = distinct(
    groups
      .flat()
      .flatMap((v) => [
        ...(v.left ? [v.left] : []),
        ...(v.right ? [v.right] : []),
      ]),
  );
  for (let i = 0; i <= ends.length; i++) {
    const left = ends[i - 1],
      right = ends[i],
      t = midpoint(left, right);
    if (groups.every((g) => g.some((iv) => member(iv, t))))
      boxes.push({ left, right });
  }
  return {
    boxes,
    reason:
      "For A s³+B s²+C s+D with positive A and B, the cubic Routh–Hurwitz criterion is equivalent to D>0 and BC−AD>0. The exact sign charts intersect on precisely these open parameter cells.",
    artifact: {
      criterion: "strict cubic Routh-Hurwitz",
      leading: format(A.terms[0][1]),
      quadratic: format(B.terms[0][1]),
      negativeConstantTermChart: first.artifact,
      negativeSecondMinorChart: second.artifact,
    },
  };
}
function strictInequality(problem: unknown, condition: Formula, R: SparseRing) {
  if (!node(condition, "Less", 2)) return cubicHurwitz(problem, condition, R);
  const [, lhs, rhs] = condition;
  if (problem !== undefined)
    return positiveQuadratic(translate(problem), lhs, rhs, R);
  const distances = absoluteDistances(lhs, rhs, R);
  if (distances) return distances;
  const p = expand(R, ["Subtract", lhs, rhs]);
  return p && polynomialSign(p);
}
export function realInequalities(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "problem"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Solve", 2)) return;
  const x = cmd[2];
  if (
    typeof x !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(x) ||
    JSON.stringify(source.domains) !== JSON.stringify({ [x]: "real" })
  )
    return;
  const proof = strictInequality(
    source.problem,
    cmd[1],
    new SparseRing([x], "lex"),
  );
  if (!proof) return;
  const { boxes } = proof;
  function assess(raw: Formula): Verdict {
    const submitted = readIntervals(translate(raw));
    if (!submitted)
      return {
        status: "unchecked",
        reason:
          "The submitted solution has an unresolved real-set representation.",
        open: ["real_interval_union"],
      };
    const ends = distinct(
      [...submitted, ...boxes].flatMap((i) => [
        ...(i.left ? [i.left] : []),
        ...(i.right ? [i.right] : []),
      ]),
    );
    const witnesses = [
      ...ends,
      ...Array.from({ length: ends.length + 1 }, (_, i) =>
        midpoint(ends[i - 1], ends[i]),
      ),
    ];
    for (const t of witnesses) {
      const expected = boxes.some((i) => member(i, t)),
        actual = submitted.some((i) => member(i, t));
      if (expected !== actual)
        return {
          status: "refuted",
          reason:
            "Membership of the proposed set disagrees with the strict inequality at the exact rational point.",
          point: {
            [x as string]: {
              numerator: String(t[0]),
              denominator: String(t[1]),
            },
          },
          artifact: { expected, submitted: actual },
        };
    }
    return {
      status: "proven",
      reason:
        proof!.reason +
        " The submitted union has the same membership on every joint endpoint and complementary cell.",
      artifact: proof!.artifact,
    };
  }
  return { value: openSet(boxes), assess, domains: { [x]: "real" } };
}
