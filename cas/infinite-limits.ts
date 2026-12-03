import { scalar, reciprocalJet } from "./local-limits.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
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
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const negative = ([n, d]: Rational): Rational => [-n, d];
type ScaledExp = { c: Rational; r: Rational }; // c exp(r)
function exactConstant(f: Formula): ScaledExp | undefined {
  const q = scalar(f);
  if (q) return { c: q, r: zero };
  if (f === "ExponentialE") return { c: one, r: one };
  if (node(f, "Exp", 1)) {
    const r = scalar(f[1]);
    if (r) return { c: one, r };
  }
  if (node(f, "Negate", 1)) {
    const a = exactConstant(f[1]);
    if (a) return { ...a, c: negative(a.c) };
  }
  if (node(f, "Multiply", 2) || node(f, "Divide", 2)) {
    const a = exactConstant(f[1]),
      b = exactConstant(f[2]);
    if (!a || !b) return;
    if (f[0] === "Divide") {
      if (!b.c[0]) return;
      return {
        c: times(a.c, rational(b.c[1], b.c[0])),
        r: plus(a.r, negative(b.r)),
      };
    }
    return { c: times(a.c, b.c), r: plus(a.r, b.r) };
  }
}
type LimitProof = ScaledExp & {
  reason: string;
  evidence: Record<string, unknown>;
};
function powers(f: Formula, x: string): LimitProof | undefined {
  if (!node(f, "Multiply", 2)) return;
  const diff = f[1] === x ? f[2] : f[2] === x ? f[1] : undefined;
  if (!node(diff, "Subtract", 2)) return;
  const p = reciprocalJet(diff[1], x, true),
    base = exactConstant(diff[2]);
  if (
    !p ||
    p.length < 2 ||
    !base ||
    format(base.c) !== "1" ||
    format(base.r) !== format(p[0])
  )
    return;
  return {
    c: p[1],
    r: p[0],
    reason:
      "With h=1/x the base tends to one and is eventually positive. The logarithm of the power is A+B h+O(h²). Exponentiation and subtraction of exp(A) leave B exp(A) h+O(h²).",
    evidence: {
      logConstant: format(p[0]),
      logLinear: format(p[1]),
      remainder: "O(1/x²)",
    },
  };
}
function exponentialDifference(
  f: Formula,
  x: string,
  R: SparseRing,
): LimitProof | undefined {
  if (!node(f, "Multiply", 2)) return;
  const scale = node(f[1], "Exp", 1) ? f[1] : f[2],
    diff = scale === f[1] ? f[2] : f[1];
  if (
    !node(scale, "Exp", 1) ||
    !node(diff, "Subtract", 2) ||
    !node(diff[1], "Exp", 1) ||
    !node(diff[2], "Exp", 1)
  )
    return;
  const u = expand(R, scale[1]),
    v = diff[2][1],
    argument = diff[1][1];
  if (
    !u ||
    !u.terms.length ||
    u.terms[0][0][0] < 1 ||
    u.terms[0][1][0] <= 0n ||
    (!node(argument, "Subtract", 2) && !node(argument, "Add", 2)) ||
    !same(argument[1], v)
  )
    return;
  const shift = argument[2];
  if (
    !node(shift, "Exp", 1) ||
    !expand(R, shift[1])?.equals(u.scale([-1n, 1n]))
  )
    return;
  const p = reciprocalJet(v, x);
  if (!p?.length) return;
  const c = argument[0] === "Subtract" ? negative(one) : one;
  return {
    c,
    r: p[0],
    reason:
      "The scale exponent is a polynomial tending to positive infinity. Factor out the common exponential. With t=±exp(−u) tending to zero, (exp(t)−1)/t tends to one by differentiability. The common exponent has the stated finite limit.",
    evidence: {
      scaleExponent: scale[1],
      shiftSign: format(c),
      commonExponentLimit: format(p[0]),
    },
  };
}
function gammaTail(
  f: Formula,
  x: string,
  R: SparseRing,
  domain: string,
): LimitProof | undefined {
  if (!node(f, "Divide", 2)) return;
  const [, n, d] = f,
    X = R.generator(x);
  const shift = (arg: Formula) => {
    const p = expand(R, arg)?.sub(X);
    if (p && p.terms.every(([[i]]) => i === 0)) return p.terms[0]?.[1] ?? zero;
  };
  if (
    domain === "integer" &&
    d === x &&
    node(n, "Power", 2) &&
    node(n[1], "Factorial", 1) &&
    same(n[2], ["Divide", 1, x])
  ) {
    const k = shift(n[1][1]);
    if (!k || k[1] !== 1n) return;
    return {
      c: one,
      r: negative(one),
      reason:
        "On the positive integer tail the shifted factorial exists. Stirling gives log((n+k)!)/n = log(n) − 1 + O(log(n)/n) for each fixed integer k. Exponentiating after division by n gives exp(−1).",
      evidence: {
        indexDomain: "integer",
        shift: format(k),
        reference: "https://dlmf.nist.gov/5.11.i",
      },
    };
  }
  if (!node(n, "Gamma", 1) || !node(d, "Multiply", 2)) return;
  const g = node(d[1], "Gamma", 1) ? d[1] : d[2],
    power = g === d[1] ? d[2] : d[1];
  if (!node(g, "Gamma", 1)) return;
  const a = shift(n[1]),
    b = shift(g[1]);
  const t = same(power, ["Sqrt", x])
    ? rational(1n, 2n)
    : node(power, "Power", 2) && power[1] === x
      ? scalar(power[2])
      : power === x
        ? one
        : undefined;
  if (!a || !b || !t) return;
  const excess = plus(plus(a, negative(b)), negative(t));
  if (excess[0] > 0n) return;
  return {
    c: excess[0] === 0n ? one : zero,
    r: zero,
    reason:
      "Both gamma arguments are eventually positive. The positive-axis gamma ratio is asymptotic to x^(a−b). Comparing the exact exponent with the denominator power yields the finite limit.",
    evidence: {
      upperShift: format(a),
      lowerShift: format(b),
      netExponent: format(excess),
      reference: "https://dlmf.nist.gov/5.11.E12",
    },
  };
}
function boundedPerturbation(
  f: Formula,
  R: SparseRing,
): LimitProof | undefined {
  if (!node(f, "Divide", 2) || !node(f[1], "Add", 2)) return;
  const d = expand(R, f[2]),
    a = f[1];
  if (!d?.terms.length || d.terms[0][0][0] < 1) return;
  const bounded = node(a[1], "Sin", 1) || node(a[1], "Cos", 1) ? a[1] : a[2];
  if (
    (!node(bounded, "Sin", 1) && !node(bounded, "Cos", 1)) ||
    !expand(R, bounded[1])
  )
    return;
  const p = expand(R, bounded === a[1] ? a[2] : a[1]);
  if (!p) return;
  const [degree, lead] = d.terms[0],
    top = p.terms[0];
  if (top && top[0][0] > degree[0]) return;
  const c =
    top && top[0][0] === degree[0]
      ? times(top[1], rational(lead[1], lead[0]))
      : zero;
  return {
    c,
    r: zero,
    reason:
      "The trigonometric term has absolute value at most one on the real axis. The polynomial denominator grows in magnitude without bound, so the perturbation vanishes. The polynomial quotient limit follows from its leading coefficients.",
    evidence: {
      bound: 1,
      denominatorDegree: degree[0],
      leadingCoefficient: format(lead),
    },
  };
}
function reciprocalTail(f: Formula, x: string): LimitProof | undefined {
  const direct = reciprocalJet(f, x);
  if (direct?.length)
    return {
      c: direct[0],
      r: zero,
      reason:
        "Set h=1/x on the positive tail. The rational analytic germ has a finite constant term and an O(h) remainder. This establishes the one-sided limit as h decreases to zero.",
      evidence: { substitution: "h=1/x", constantTerm: format(direct[0]) },
    };
  const logarithm = reciprocalJet(f, x, true);
  if (logarithm?.length)
    return {
      c: one,
      r: logarithm[0],
      reason:
        "After h=1/x the base tends to one and is eventually positive. The exponent times its real logarithm extends analytically to a finite value at h=0. Continuity of exp gives the proposed limit.",
      evidence: { substitution: "h=1/x", logConstant: format(logarithm[0]) },
    };
}
export function infiniteLimit(f: Formula, x: string, domain: string) {
  const R = new SparseRing([x], "lex");
  const proof =
    gammaTail(f, x, R, domain) ??
    powers(f, x) ??
    exponentialDifference(f, x, R) ??
    boundedPerturbation(f, R) ??
    reciprocalTail(f, x);
  if (!proof) return;
  const { c, r } = proof;
  const coefficient = numberValue(c),
    exponential: Formula = r[0] ? ["Exp", numberValue(r)] : 1;
  const value: Formula =
    !c[0] || exponential === 1
      ? coefficient
      : coefficient === 1
        ? exponential
        : ["Multiply", coefficient, exponential];
  function assess(v: Formula): Verdict {
    const a = exactConstant(translate(v));
    if (
      !a ||
      format(a.c) !== format(c) ||
      (c[0] !== 0n && format(a.r) !== format(r))
    )
      return {
        status: "unchecked",
        reason:
          "The proposed constant does not satisfy the exact asymptotic identity.",
        open: ["asymptotic_value"],
      };
    return {
      status: "proven",
      reason: proof!.reason,
      artifact: {
        at: "positive infinity",
        ...proof!.evidence,
        coefficient: format(c),
        exponent: format(r),
      },
    };
  }
  return { value, assess, domains: { [x]: domain } };
}
