// Real cubic Bernoulli equations y' + a y = P(x) y^3. Each nonzero
// solution has fixed sign on its interval, so z=1/y² gives a linear ODE.
import {
  format,
  one,
  plus,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { literal, type Formula } from "./logarithmic.ts";
import {
  differentiateX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import type { Verdict } from "./trace.ts";

const is = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const neg = (a: Rational): Rational => [-a[0], a[1]];
const sub = (a: Rational, b: Rational) => plus(a, neg(b));
const ratio = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
const coord = ([n, d]: Rational) => ({
  numerator: String(n),
  denominator: String(d),
});
function numberFormula(r: Rational): Formula {
  const f = literal(r);
  if (f === undefined)
    throw RangeError("ODE coefficient exceeds the exact literal budget");
  return f;
}
function expression(p: SparsePolynomial): Formula {
  const f = polynomialFormula(p);
  if (f === undefined)
    throw RangeError("ODE polynomial exceeds the expression budget");
  return f;
}
function scalar(p: SparsePolynomial | undefined): Rational | undefined {
  return p && p.terms.every(([e]) => e[0] === 0)
    ? (p.terms[0]?.[1] ?? zero)
    : undefined;
}
function at(p: SparsePolynomial, x: Rational): Rational {
  return p.terms.reduce(
    (s, [[k], c]) =>
      plus(s, times(c, rational(x[0] ** BigInt(k), x[1] ** BigInt(k)))),
    zero,
  );
}
function polynomialPart(p: SparsePolynomial, rate: Rational) {
  // q' - rate*q = -2P. For nonzero rate, compare coefficients
  // descending from the leading term. For zero rate integrate -2P.
  const coefficients = new Map(p.terms.map(([[k], c]) => [k, c]));
  const terms: [number[], string][] = [];
  let next = zero;
  for (let k = p.terms[0]?.[0][0] ?? 0; k >= 0; k--) {
    const c = coefficients.get(k) ?? zero;
    const q = rate[0]
      ? ratio(
          plus(times(rational(2n), c), times(rational(BigInt(k + 1)), next)),
          rate,
        )
      : times(c, rational(-2n, BigInt(k + 1)));
    terms.push([[rate[0] ? k : k + 1], format(q)]);
    next = q;
  }
  return p.ring.fromTerms(terms);
}

function study(source: Record<string, unknown>) {
  const cmd = source.command;
  if (!is(cmd, "DSolve", 3)) return;
  const [, eqs, y, x] = cmd;
  if (
    typeof x !== "string" ||
    typeof y !== "string" ||
    !(/^[a-z][A-Za-z0-9_]*$/.test(x) && /^[a-z][A-Za-z0-9_]*$/.test(y)) ||
    x === y ||
    !Array.isArray(eqs) ||
    eqs[0] !== "List" ||
    eqs.length < 2 ||
    eqs.length > 3
  )
    return;
  const eq = eqs[1],
    ics = eqs.slice(2);
  if (
    !is(eq, "Equal", 2) ||
    ("equation" in source && !same(source.equation, eq)) ||
    ("initial" in source && !same(source.initial, ics))
  )
    return;
  if (
    !Object.keys(source).every((k) =>
      ["command", "initial", "equation", "domains", "premises"].includes(k),
    ) ||
    ("domains" in source &&
      !same(source.domains, {}) &&
      !same(source.domains, { [x]: "real" })) ||
    ("premises" in source && !same(source.premises, []))
  )
    return;
  const R = new SparseRing([x], "lex"),
    yt: Formula = [y, x],
    dy: Formula = ["D", yt, x],
    cube: Formula = ["Power", yt, 3];
  const factor = (v: Formula, atom: Formula): Formula | undefined =>
    same(v, atom)
      ? 1
      : is(v, "Multiply", 2)
        ? same(v[1], atom)
          ? v[2]
          : same(v[2], atom)
            ? v[1]
            : undefined
        : undefined;
  const lhs = eq[1];
  const aForm = same(lhs, dy)
    ? 0
    : is(lhs, "Add", 2)
      ? same(lhs[1], dy)
        ? factor(lhs[2], yt)
        : same(lhs[2], dy)
          ? factor(lhs[1], yt)
          : undefined
      : undefined;
  const pForm = factor(eq[2], cube);
  if (aForm === undefined || pForm === undefined) return;
  const a = scalar(expand(R, aForm)),
    p = expand(R, pForm);
  if (!a || !p || (p.terms[0]?.[0][0] ?? 0) > 20) return;
  const rate = times(rational(2n), a);
  const q = polynomialPart(p, rate);
  let iv: { x: Rational; y: Rational } | undefined;
  if (ics.length) {
    const cond = ics[0];
    if (!is(cond, "Equal", 2) || !is(cond[1], y, 1)) return;
    const x0 = scalar(expand(R, cond[1][1])),
      y0 = scalar(expand(R, cond[2]));
    if (!x0 || !y0) return;
    iv = { x: x0, y: y0 };
  }
  const data = iv,
    parameter = "C1";
  const delta =
    data && data.x[0] ? (["Subtract", x, numberFormula(data.x)] as Formula) : x;
  const phase: Formula = !rate[0]
    ? 0
    : rate[0] === rate[1]
      ? delta
      : ["Multiply", numberFormula(rate), delta];
  const freeOrFixed: Formula = data?.y[0]
    ? numberFormula(sub(ratio(one, times(data.y, data.y)), at(q, data.x)))
    : parameter;
  const z: Formula = [
    "Add",
    expression(q),
    ["Multiply", freeOrFixed, ["Exp", phase]],
  ];
  const positive = (u: Formula): Formula => ["Greater", u, 0];
  const guard = (u: Formula): Formula =>
    data
      ? positive(u)
      : ["And", ["Element", parameter, "RealNumbers"], positive(u)];
  const branch = (sign: number): Formula => [
    "ConditionalExpression",
    ["Divide", sign, ["Sqrt", z]],
    guard(z),
  ];
  const value: Formula = data
    ? data.y[0] === 0n
      ? 0
      : branch(data.y[0] > 0n ? 1 : -1)
    : ["Set", branch(1), branch(-1), 0];
  function parseBranch(v: unknown) {
    if (
      !is(v, "ConditionalExpression", 2) ||
      !is(v[1], "Divide", 2) ||
      !is(v[1][2], "Sqrt", 1)
    )
      return;
    const sign = v[1][1],
      rad = v[1][2][1];
    if (
      (sign !== 1 && sign !== -1) ||
      !same(v[2], guard(rad)) ||
      !is(rad, "Add", 2) ||
      !is(rad[2], "Multiply", 2) ||
      !is(rad[2][2], "Exp", 1)
    )
      return;
    const poly = expand(R, rad[1]),
      h = expand(R, rad[2][2][1]);
    const c = data
      ? scalar(expand(R, rad[2][1]))
      : same(rad[2][1], parameter)
        ? one
        : undefined;
    if (!poly || !h || !c) return;
    // The exponential can have any constant phase shift for the general solution.
    // For an IVP the normalized phase at x0 lets us check z(x0) over Q.
    if (data && at(h, data.x)[0] !== 0n) return;
    const mismatch = R.constant(format(rate)).sub(differentiateX(h));
    const residual = poly
      .scale(rate)
      .sub(differentiateX(poly))
      .sub(p!.scale(rational(2n)));
    return { sign, rad, poly, h, c, residual, mismatch };
  }
  type Branch = NonNullable<ReturnType<typeof parseBranch>>;
  function inspect(v: unknown) {
    const all = Array.isArray(v) && v[0] === "Set" ? v.slice(1) : [v];
    let hasZero = false;
    const branches: Branch[] = [];
    for (const entry of all) {
      if (entry === 0) {
        hasZero = true;
        continue;
      }
      const record = parseBranch(entry);
      if (!record) return;
      branches.push(record);
    }
    return { hasZero, branches };
  }
  function assess(v: unknown): Verdict {
    const claim = inspect(v);
    const unresolved = (id: string, artifact?: unknown): Verdict => ({
      status: "unchecked",
      reason: "The submitted Bernoulli solution has an open obligation.",
      open: [id],
      artifact,
    });
    if (!claim || (!claim.hasZero && !claim.branches.length))
      return unresolved("real_solution_branches_and_domains");
    const residualOK = claim.branches.every(
      (b) => !b.residual.terms.length && (!b.c[0] || !b.mismatch.terms.length),
    );
    const general =
      claim.hasZero &&
      [1, -1].every((s) => claim.branches.some((b) => b.sign === s));
    const matchesDatum = (b: Branch) => {
      if (!data || !data.y[0]) return false;
      const rad = plus(at(b.poly, data.x), b.c);
      return (
        (data.y[0] > 0n ? 1 : -1) === b.sign &&
        sub(times(rad, times(data.y, data.y)), one)[0] === 0n
      );
    };
    const ivOK =
      data &&
      (!claim.hasZero || !data.y[0]) &&
      claim.branches.every(matchesDatum);
    const obligations = {
      regularity: "proven",
      residual: residualOK ? "proven" : "unchecked",
      generality: data
        ? "not claimed"
        : residualOK && general
          ? "proven"
          : "unchecked",
      initial: data ? (ivOK ? "proven" : "unchecked") : "not specified",
      uniqueness: data ? "proven" : "not claimed",
    };
    const artifact = {
      obligations,
      substitution: "z = 1/y²",
      linearEquation: "z' - 2a z = -2P",
      domain:
        "Every nonzero branch lives on each connected component of its strict radicand positivity set. For an IVP take the component containing its initial point. The zero branch is defined on the real line.",
      nonzeroBranches: claim.branches.map((b) => ({
        sign: b.sign,
        domain: positive(b.rad),
        polynomialResidual: b.residual.toJSON(),
        exponentialResidualMultiplier: b.mismatch.toJSON(),
      })),
      zeroBranch: claim.hasZero,
      uniqueness:
        "The polynomial vector field is locally Lipschitz in y; a solution that meets zero is identically zero on its interval.",
      ...(data
        ? {
            initialAt: numberFormula(data.x),
            initialValue: numberFormula(data.y),
          }
        : { parameter, parameterDomain: "real" }),
    };
    if (!residualOK) {
      const t = data?.x ?? zero;
      for (const b of claim.branches) {
        if (at(b.h, t)[0]) continue;
        const q0 = at(b.poly, t);
        // With h(t)=0 the radicand and the residual numerator are rational.
        // Two positive radicands suffice to catch a nonzero affine numerator.
        const center = sub(one, q0);
        for (const c of data ? [b.c] : [center, plus(center, one)]) {
          if (plus(q0, c)[0] <= 0n) continue;
          const numerator = plus(
            at(b.residual, t),
            times(c, at(b.mismatch, t)),
          );
          if (!numerator[0]) continue;
          return {
            status: "refuted",
            reason:
              "The exact residual numerator is nonzero where the submitted branch has positive radicand.",
            point: {
              [x as string]: coord(t),
              ...(!data ? { [parameter]: coord(c) } : {}),
            },
            artifact: {
              ...artifact,
              witnessBranch: b.sign,
              residualNumerator: format(numerator),
              obligations: { ...obligations, residual: "refuted" },
            },
          };
        }
      }
      return unresolved("differential_residual", artifact);
    }
    if (data && !ivOK) {
      // At its initial point every admitted candidate must equal the stated datum.
      return {
        status: "refuted",
        reason:
          "The submitted branch has the wrong sign, value or domain at the exact initial point.",
        point: { [x as string]: coord(data.x) },
        artifact: {
          ...artifact,
          obligations: { ...obligations, initial: "refuted" },
        },
      };
    }
    if (!data && !general)
      return unresolved("all_real_solution_branches", artifact);
    return {
      status: "proven",
      reason: data
        ? "Substitution gives zero residual, and the candidate attains the exact initial datum. Local uniqueness selects its branch on the connected interval through that point."
        : "For each sign, the residual vanishes on the positive-radicand intervals. The integrating factor gives every solution of the transformed linear equation with one real constant. Local uniqueness accounts separately for the identically zero solution.",
      artifact,
    };
  }
  function post(v: unknown): Formula[] | undefined {
    const claim = inspect(v);
    if (!claim || (!claim.hasZero && !claim.branches.length)) return;
    // The reference task sets arbitrary integration constants to one. Retain
    // the denominator even after cancellation so the sample must be in-domain.
    const result: Formula[] = claim.branches.map((b) => {
      const e: Formula = [
        "Multiply",
        numberFormula(b.c),
        ["Exp", expression(b.h)],
      ];
      const u: Formula = ["Add", expression(b.poly), e];
      const n: Formula = [
        "Add",
        expression(b.residual),
        ["Multiply", expression(b.mismatch), e],
      ];
      return [
        "Divide",
        ["Multiply", b.sign, n],
        ["Multiply", 2, ["Multiply", u, ["Sqrt", u]]],
      ];
    });
    if (claim.hasZero) result.push(0);
    return result;
  }
  return { value, assess, post };
}

export function firstOrderStudy(source: unknown) {
  if (!source || typeof source !== "object") return;
  try {
    return study(source as Record<string, unknown>);
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
  }
}
