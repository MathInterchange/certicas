import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  degree,
  rationalFraction,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const pos = (v: F): F => ["Greater", v, 0],
  neg = (v: F) => mul(-1, v);
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const power = (v: F, k: F): F => (k === 0 ? 1 : k === 1 ? v : ["Power", v, k]);
const equal = (v: F): F => ["Equal", v, 0];
const cases = (v: F, zero: F, other: F): F =>
  typeof v === "number"
    ? v === 0
      ? zero
      : other
    : ["Which", equal(v), zero, "True", other];
function inverseSquarePhase(input: F, ring: SparseRing) {
  if (typeof input !== "object" || input[0] !== "Divide") return;
  const [exp, weight] = input.slice(1);
  if (
    typeof exp !== "object" ||
    exp[0] !== "Power" ||
    hasX(exp[1]) ||
    typeof weight !== "object" ||
    weight[0] !== "Power" ||
    weight[2] !== 2
  )
    return;
  const base = exp[1],
    phase = exp[2];
  if (
    typeof phase !== "object" ||
    phase[0] !== "Divide" ||
    hasX(phase[1]) ||
    typeof phase[2] !== "object" ||
    phase[2][0] !== "Power" ||
    phase[2][2] !== 2
  )
    return;
  const affine = (v: F) => {
    const p = expand(ring, v);
    if (!p || degree(p) !== 1) return;
    const c = polynomialFormula(coefficientX(p, 0)),
      d = polynomialFormula(coefficientX(p, 1));
    if (c !== undefined && d !== undefined) return [c, d] as const;
  };
  if (!expand(ring, base) || !expand(ring, phase[1])) return;
  const line = phase[2][1],
    denominator = weight[1];
  const ab = affine(line),
    gh = affine(denominator);
  if (!ab || !gh) return;
  const [a, b] = ab,
    [g, h] = gh;
  const t = div(1, line),
    anchor = add(a, b),
    t0 = div(1, anchor),
    delta = sub(t, t0);
  const slope = sub(mul(g, b), mul(h, a)),
    V0 = add(h, mul(slope, t0));
  const k = mul(phase[1], ["Ln", base]);
  const z = div(neg(mul(slope, delta)), V0);
  const value = mul(
    div(mul(neg(b), ["Exp", mul(k, pow(t0, 2))]), pow(V0, 2)),
    mul(delta, [
      "ConfluentEulerMoment",
      ["List", 2],
      ["List", z],
      mul(mul(2, k), mul(t0, delta)),
      mul(k, pow(delta, 2)),
    ]),
  );
  const guards: F[] = [
    pos(base),
    ["NotEqual", b, 0],
    ["NotEqual", anchor, 0],
    ["NotEqual", line, 0],
    ["NotEqual", V0, 0],
    ["Less", ["Re", z], 1],
  ];
  const premises = guards.map((f, i) => ({
    id: "inverse-square-phase-" + i,
    expression: mathExpression(f),
  }));
  return {
    method:
      "integrate an inverse-square exponential in its reciprocal coordinate",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(value) !== JSON.stringify(f))
        return {
          status: "unchecked",
          open: ["reciprocal_gaussian_moment"],
          reason:
            "The submitted reciprocal Gaussian moment differs from the checked formula.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "With t=1/(a+bx), dx/(g+hx)² becomes −b dt/(h+(gb−ha)t)². The phase is kt². Normalize the remaining affine factor at x=1 and integrate its quadratic exponential by the confluent Euler coefficients on the regular segment. Differentiating its endpoint recovers the submitted differential.",
        artifact: {
          coordinate: t,
          anchor: t0,
          phaseCoefficient: k,
          denominatorSlope: slope,
          nonElementarity:
            "If k, h and gb−ha are nonzero, the rational amplitude has a double pole at a nonzero t*. Liouville’s exponential criterion requires a rational R with R′+2ktR proportional to (t−t*)⁻². Its required simple pole produces a nonzero (t−t*)⁻¹ coefficient, absent from the source.",
        },
      };
    },
  };
}

export function exponentialPowerMoment(
  input: F,
  parameters: readonly string[],
) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    g = new Map<string, F>();
  const reciprocal = inverseSquarePhase(input, ring);
  if (reciprocal) return reciprocal;
  const guard = (f: F) => g.set(JSON.stringify(f), f);
  const scalar = (v: F) => !hasX(v) && !!expand(ring, v);
  let base: F = 1,
    exponent: F = 1,
    multiplier: F = 1,
    multiplierOrder: F = 1;
  function phase(v: F): boolean {
    if (typeof v !== "object" || v[0] !== "Power" || v.length !== 3)
      return false;
    if (scalar(v[1]) && hasX(v[2])) {
      base = v[1];
      exponent = v[2];
      return true;
    }
    if (!scalar(v[2])) return false;
    const inside = v[1];
    if (
      typeof inside !== "object" ||
      inside[0] !== "Multiply" ||
      inside.length !== 3
    )
      return false;
    for (const [a, b] of [
      [inside[1], inside[2]],
      [inside[2], inside[1]],
    ])
      if (
        scalar(a) &&
        typeof b === "object" &&
        b[0] === "Power" &&
        b.length === 3 &&
        scalar(b[1]) &&
        hasX(b[2])
      ) {
        multiplier = a;
        multiplierOrder = v[2];
        base = b[1];
        exponent = b[2];
        return true;
      }
    return false;
  }
  let weight: F = 1,
    m: F = 0;
  if (!phase(input)) {
    if (
      typeof input !== "object" ||
      input[0] !== "Multiply" ||
      input.length !== 3
    )
      return;
    const f = phase(input[1])
      ? input[2]
      : phase(input[2])
        ? input[1]
        : undefined;
    if (
      typeof f !== "object" ||
      f[0] !== "Power" ||
      f.length !== 3 ||
      !scalar(f[2])
    )
      return;
    weight = f[1];
    m = f[2];
  }
  const W = expand(ring, weight),
    fraction = rationalFraction(exponent, ring, g);
  if (
    !W ||
    degree(W) > 1 ||
    !fraction ||
    degree(fraction[1]) > 1 ||
    degree(fraction[0]) > (degree(fraction[1]) ? 1 : 2)
  )
    return;
  const [N, D] = fraction;
  const coeff = (p: typeof N, n: number) =>
    polynomialFormula(coefficientX(p, n));
  const A = coeff(W, 0),
    B = coeff(W, 1),
    n0 = coeff(N, 0),
    n1 = coeff(N, 1),
    n2 = coeff(N, 2),
    d0 = coeff(D, 0),
    d1 = coeff(D, 1);
  if (
    A === undefined ||
    B === undefined ||
    n0 === undefined ||
    n1 === undefined ||
    n2 === undefined ||
    d0 === undefined ||
    d1 === undefined ||
    A === 0 ||
    d0 === 0
  )
    return;
  guard(pos(base));
  const log: F = ["Ln", base],
    k = mul(multiplierOrder, log),
    initial: F = ["Exp", mul(k, div(n0, d0))];
  if (multiplier !== 1) {
    guard(pos(multiplier));
    guard(["Less", ["Abs", ["Im", mul(log, exponent)]], "Pi"]);
  }
  let value: F,
    branch = "confluent",
    argument: string;
  if (weight === 1 && d1 === 0 && n2 !== 0) {
    const c = mul(k, div(n2, d0)),
      b = mul(k, div(n1, d0)),
      x: F = "x";
    const gaussian = (sign: number): F => {
      const root: F = ["Sqrt", mul(sign, c)],
        arg = mul(root, add(x, div(b, mul(2, c))));
      return div(
        mul(mul(["Sqrt", "Pi"], ["Exp", neg(div(pow(b, 2), mul(4, c)))]), [
          sign === 1 ? "Erfi" : "Erf",
          arg,
        ]),
        mul(2, root),
      );
    };
    value = mul(
      mul(power(multiplier, multiplierOrder), initial),
      cases(c, cases(b, x, div(["Exp", mul(b, x)], b)), [
        "Which",
        pos(c),
        gaussian(1),
        "True",
        gaussian(-1),
      ]),
    );
    branch = "gaussian";
    argument =
      "Completing the square gives erf or erfi according to the real quadratic coefficient. Vanishing quadratic and linear coefficients give the exponential or constant case. For nonzero quadratic coefficient the rational equation R′+(2cx+b)R=1 has no solution: any finite pole survives differentiation, and the leading polynomial degree on the left exceeds zero. Liouville’s exponential criterion therefore excludes an elementary primitive on this stratum.";
  } else {
    guard(pos(A));
    const orders: F[] = [],
      args: F[] = [];
    let delta: F,
      linear: F,
      quadratic: F = 0,
      jacobian: F = 1;
    if (d1 === 0) {
      delta = "x";
      linear = mul(mul(k, div(n1, d0)), delta);
      quadratic = mul(mul(k, div(n2, d0)), pow(delta, 2));
      if (B !== 0) {
        guard(pos(["Re", weight]));
        orders.push(neg(m));
        args.push(neg(div(mul(B, delta), A)));
      }
    } else {
      const t = div(1, add(d0, mul(d1, "x"))),
        t0 = div(1, d0);
      guard(pos(d0));
      guard(["NotEqual", d1, 0]);
      guard(pos(["Re", t]));
      const coefficient = sub(A, div(mul(B, d0), d1)),
        wt = add(mul(coefficient, t), div(B, d1));
      guard(pos(["Re", wt]));
      delta = sub(t, t0);
      jacobian = neg(div(pow(d0, 2), d1));
      linear = mul(mul(k, sub(n0, div(mul(n1, d0), d1))), delta);
      orders.push(add(m, 2), neg(m));
      args.push(
        neg(div(delta, t0)),
        neg(div(mul(coefficient, delta), mul(A, t0))),
      );
    }
    value = mul(
      mul(mul(power(multiplier, multiplierOrder), power(A, m)), initial),
      mul(mul(jacobian, delta), [
        "ConfluentEulerMoment",
        ["List", ...orders],
        ["List", ...args],
        linear,
        quadratic,
      ]),
    );
    argument =
      "In an affine coordinate, or t=1/(d₀+d₁x) for a homographic phase, the exponent is at most quadratic. The weight and Jacobian are powers of the displayed affine factors. On the segment from its fixed anchor each normalized factor lies on the principal branch. Expanding their product times exp(Lu+Qu²) gives the confluent Euler coefficients. Division by j+1 integrates each local coefficient and analytic continuation along the regular segment gives the submitted value.";
  }
  const premises = [...g.values()]
    .filter(
      (f) =>
        !(
          typeof f === "object" &&
          f[0] === "Greater" &&
          typeof f[1] === "number" &&
          f[1] > 0
        ),
    )
    .map((f, i) => ({
      id: "exponential-moment-" + i,
      expression: mathExpression(f),
    }));
  return {
    method:
      branch === "gaussian"
        ? "complete the square in the exponential"
        : "integrate a weighted affine, quadratic or homographic exponential",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["exponential_moment_identity"],
          reason:
            "The submitted phase, weight or normalization differs from the checked moment.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason: argument,
        artifact: { phase: exponent, base, weight, order: m, method: branch },
      };
    },
  };
}
