// Binomial expansion in y^r followed by Kummer's exponential moments of log y.
import type { Formula as F } from "./logarithmic.ts";
import { scalar as rationalConstant } from "./local-limits.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const node = (f: F, op: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === op && f.length === (op === "Ln" ? 2 : 3);
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const pow = (u: F, k: F): F => (k === 1 ? u : ["Power", u, k]);

export function binomialLogMoment(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex");
  const scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  function split(f: F, op: string, identity: number): [F, F] {
    if (node(f, op)) {
      if (scalar(f[1])) return [f[1], f[2]];
      if (scalar(f[2])) return [f[2], f[1]];
    }
    return [identity, f];
  }
  function affine(v: F): [F, F] | undefined {
    const poly = expand(ring, v);
    if (!poly || poly.terms.some(([e]) => e[0] > 1)) return;
    const a = polynomialFormula(coefficientX(poly, 0)),
      b = polynomialFormula(coefficientX(poly, 1));
    if (a !== undefined && b !== undefined && b !== 0) return [a, b];
  }
  // Peel inverses and integer outer powers without changing a fractional power's branch.
  const factors: { base: F; order: F; denominator: boolean }[] = [];
  function collect(f: F, k: number, denominator = false) {
    if (node(f, "Multiply") || node(f, "Divide")) {
      collect(f[1], k, denominator);
      collect(
        f[2],
        f[0] === "Divide" ? -k : k,
        denominator || f[0] === "Divide",
      );
    } else if (
      node(f, "Power") &&
      typeof f[2] === "number" &&
      Number.isSafeInteger(f[2]) &&
      f[2] !== 0 &&
      Number.isSafeInteger(k * f[2])
    ) {
      collect(f[1], k * f[2], denominator || f[2] < 0);
    } else if (node(f, "Power") && scalar(f[2]))
      factors.push({ base: f[1], order: mul(k, f[2]), denominator });
    else factors.push({ base: f, order: k, denominator });
  }
  collect(input, 1);
  const logs = factors.flatMap((f, i) => {
    const [a, term] = split(f.base, "Add", 0),
      [b, log] = split(term, "Multiply", 1);
    if (!node(log, "Ln")) return [];
    const [c, core] = split(log[1], "Multiply", 1);
    const [y, n] = node(core, "Power") ? [core[1], core[2]] : [core, 1];
    const axis = affine(y);
    return axis && scalar(n) ? [{ i, a, b, c, y, n, axis, p: f.order }] : [];
  });
  // A numerator linear in the same log splits into two consecutive Kummer moments.
  if (logs.length === 2 && factors.length === 2) {
    const linear = logs.find((term) => term.p === 1),
      powered = logs.find((term) => term !== linear);
    const order = powered && rationalConstant(powered.p);
    if (
      !linear ||
      !powered ||
      !order ||
      order[0] >= 0n ||
      order[0] <= -order[1] ||
      !same(linear.c, powered.c) ||
      !same(linear.y, powered.y) ||
      !same(linear.n, powered.n)
    )
      return;
    const {
      a,
      b,
      c,
      y,
      n,
      p,
      axis: [, slope],
    } = powered;
    const intercept = add(a, mul(b, ["Ln", c])),
      k = mul(b, n),
      T = add(intercept, mul(k, ["Ln", y]));
    const beta = div(linear.b, b),
      alpha = sub(linear.a, mul(beta, a));
    const moment = (order: F): F => [
      "BinomialKummerMoment",
      intercept,
      k,
      0,
      1,
      0,
      1,
      0,
      order,
      y,
    ];
    const value = div(
      add(mul(alpha, moment(p)), mul(beta, moment(add(p, 1)))),
      slope,
    );
    const guards: F[] = [
      ["Greater", c, 0],
      ["NotEqual", slope, 0],
      ["NotEqual", k, 0],
      ["Greater", ["Re", y], 0],
      ["Less", ["Abs", mul(n, ["Im", ["Ln", y]])], "Pi"],
      ["Greater", intercept, 0],
      ["Greater", ["Re", T], 0],
    ];
    const premises = guards.map((f, i) => ({
      id: "consecutive-log-moments-" + i,
      expression: mathExpression(f),
    }));
    return {
      method:
        "integrate two consecutive powers of the same logarithmic coordinate",
      complexVariable: true,
      premises,
      value: () => structuredClone(value),
      assess(v: F): Verdict {
        if (!same(v, value))
          return {
            status: "unchecked",
            open: ["consecutive_logarithmic_moments"],
            reason:
              "The submitted orders or affine numerator differ from the checked decomposition.",
          };
        return {
          status: "proven",
          used: premises.map((v) => v.id),
          reason:
            "With T=a+b log(c y^n), write the numerator as A−Ba/b+(B/b)T. Its product with T^p splits into consecutive powers p and p+1. On the declared branch dy=y dT/(bn), so the two Kummer moments differentiate to those powers. Dividing by the slope of y restores the original variable.",
          artifact: {
            coordinate: y,
            order: p,
            upperOrder: add(p, 1),
            constant: alpha,
            linear: beta,
          },
        };
      },
    };
  }
  if (logs.length !== 1) return;
  const {
    i,
    a,
    b,
    c,
    y,
    n,
    axis: [offset, slope],
    p,
  } = logs[0];
  let m: F = 0,
    binomial: { d: F; e: F; r: F; q: F } | undefined;
  for (const [j, { base, order }] of factors.entries()) {
    if (i === j) continue;
    if (same(base, y)) {
      m = add(m, order);
      continue;
    }
    if (binomial) return;
    const [constant, term] = split(base, "Add", 0),
      [coefficient, monomial] = split(term, "Multiply", 1);
    if (
      node(base, "Add") &&
      node(monomial, "Power") &&
      same(monomial[1], y) &&
      scalar(monomial[2])
    ) {
      binomial = { d: constant, e: coefficient, r: monomial[2], q: order };
      continue;
    }
    const linear = affine(base);
    if (!linear) return;
    const e = div(linear[1], slope);
    binomial = { d: sub(linear[0], mul(e, offset)), e, r: 1, q: order };
  }
  if (!binomial) return;
  let { d, e, r, q } = binomial;
  const k = mul(b, n),
    intercept = add(a, mul(b, ["Ln", c]));
  const t = add(intercept, mul(k, ["Ln", y]));
  const guards: [string, F][] = [];
  for (const [j, f] of factors.entries())
    if (j !== i && f.denominator && !same(f.base, y))
      guards.push(["original-binomial-divisor", ["NotEqual", f.base, 0]]);
  if (factors[i].denominator)
    guards.push(["original-log-divisor", ["NotEqual", t, 0]]);
  // With a translated affine coordinate the coefficient of y is often the
  // natural scale. Factor e*y^r before expanding the remaining binomial.
  if (offset !== 0) {
    guards.push([
      "binomial-phase",
      ["Less", ["Abs", mul(r, ["Im", ["Ln", y]])], ["Divide", "Pi", 2]],
    ]);
    [d, e] = [e, d];
    m = add(m, mul(r, q));
    r = mul(-1, r);
  }
  const anchor = offset === 0 ? 1 : offset;
  if (anchor !== 1)
    guards.push(["positive-log-anchor", ["Greater", anchor, 0]]);
  const w = div(y, anchor),
    L = anchor === 1 ? intercept : add(intercept, mul(k, ["Ln", anchor]));
  const E = anchor === 1 ? e : mul(e, pow(anchor, r)),
    prefactor = anchor === 1 ? 1 : pow(anchor, add(m, 1));
  const value = div(
    mul(prefactor, ["BinomialKummerMoment", L, k, m, d, E, r, q, p, w]),
    slope,
  );
  const finite: F = ["And", ["Element", q, "Integers"], ["GreaterEqual", q, 0]];
  const negativeInteger: F = [
    "And",
    finite,
    ["Element", p, "Integers"],
    ["Less", p, 0],
    ["NotEqual", ["Re", t], 0],
  ];
  guards.push(
    ["log-scale", ["Greater", c, 0]],
    ["log-slope", ["NotEqual", k, 0]],
    ["coordinate-slope", ["NotEqual", slope, 0]],
    ["coordinate-half-plane", ["Greater", ["Re", y], 0]],
    ["log-winding", ["Less", ["Abs", mul(n, ["Im", ["Ln", y]])], "Pi"]],
    ["binomial-scale", ["Greater", d, 0]],
    ["anchor-radius", ["Or", finite, ["Less", ["Abs", div(E, d)], 1]]],
    [
      "target-radius",
      ["Or", finite, ["Less", ["Abs", div(mul(E, pow(w, r)), d)], 1]],
    ],
    [
      "log-power-branch",
      [
        "Or",
        negativeInteger,
        [
          "And",
          ["Greater", p, -1],
          [
            "Or",
            ["And", ["Element", p, "Integers"], ["GreaterEqual", p, 0]],
            ["And", ["Greater", L, 0], ["Greater", ["Re", t], 0]],
          ],
        ],
      ],
    ],
  );
  const premises = guards
    .filter(
      ([, g]) =>
        !(
          typeof g === "object" &&
          typeof g[1] === "number" &&
          ((g[0] === "Greater" && g[1] > Number(g[2])) ||
            (g[0] === "NotEqual" && g[1] !== g[2]))
        ),
    )
    .map(([id, f]) => ({ id, expression: mathExpression(f) }));
  return {
    method: "integrate binomial powers against affine logarithmic moments",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      if (!same(candidate, value))
        return {
          status: "unchecked",
          open: ["binomial_kummer_coefficients"],
          reason:
            "The submitted coefficients, logarithmic coordinate or Jacobian differ from the derived series.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "In the coordinate t=a+b log(c y^n), dy=y dt/k. The binomial series is normally convergent between the fixed anchor and the target along the segment in log(y) by the two endpoint bounds. Its jth term is proportional to t^p exp((m+1+rj)t/k). Kummer’s exponential moment differentiates to this term for p>−1. For a terminating binomial and negative integer p, the exponential integral gives the inverse first moment and integration by parts lowers its order on each side of t=0. Summing and restoring the affine Jacobian gives the source on the stated branch.",
        artifact: {
          coordinate: y,
          coordinateSlope: slope,
          logarithmicSlope: k,
          anchor,
          binomialOrder: q,
          logOrder: p,
        },
      };
    },
  };
}
