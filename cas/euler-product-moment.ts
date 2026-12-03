// Euler's Lauricella primitive of a polynomial times powers of binomials in x^n.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { plusF as add, timesF as mul, overF as div } from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import { scalar } from "./local-limits.ts";
import type { Verdict } from "./trace.ts";
const hasX = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(hasX));
const pow = (v: F, p: F): F => (p === 1 ? v : ["Power", v, p]);
const pos = (v: F): F => ["Greater", v, 0];

export function eulerProductMoment(input: F, parameters: readonly string[]) {
  const direct = productMoment(input, parameters);
  if (
    typeof input !== "object" ||
    input[0] !== "Divide" ||
    typeof input[1] !== "object" ||
    input[1][0] !== "Sqrt" ||
    typeof input[2] !== "object" ||
    input[2][0] !== "Sqrt"
  )
    return direct;
  const [P, Q] = [input[1][1], input[2][1]];
  const ring = new SparseRing(["x", ...parameters], "lex");
  const pair = [expand(ring, P), expand(ring, Q)] as const;
  if (!pair[0] || !pair[1]) return direct;
  const degrees = new Set(
    [...pair[0].terms, ...pair[1].terms].map(([v]) => v[0]),
  );
  const n = Math.max(...degrees);
  if (degrees.size !== 2 || !degrees.has(0)) return direct;
  const a = polynomialFormula(coefficientX(pair[0], 0));
  const b = polynomialFormula(coefficientX(pair[0], n));
  const d = polynomialFormula(coefficientX(pair[1], n));
  if (a === undefined || b === undefined || d === undefined) return direct;
  const rotated = productMoment(
    ["Divide", ["Sqrt", ["Negate", P]], ["Sqrt", ["Negate", Q]]],
    parameters,
  );
  if (!rotated) return direct;
  const conditions = (study: typeof rotated) =>
    study.premises.map((p): F => JSON.parse(p.expression.source.text));
  const negative: F = ["And", pos(mul(b, d)), ...conditions(rotated)];
  const region: F = direct
    ? ["Or", ["And", ...conditions(direct)], negative]
    : negative;
  const value: F = direct
    ? ["Which", pos(a), direct.value(), "True", rotated.value()]
    : rotated.value();
  const premises = [
    { id: "root-quotient-domain", expression: mathExpression(region) },
  ];
  return {
    method: "integrate a quotient of principal roots on both half-planes",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(value) !== JSON.stringify(f))
        return {
          status: "unchecked",
          open: ["principal_root_quotient"],
          reason:
            "The root quotient or branch selector differs from the checked formula.",
        };
      return {
        status: "proven",
        used: [premises[0].id],
        reason:
          "The positive chart uses the Euler product directly. On the reflected chart the real parts of both radicands are negative. Their imaginary parts are b Im(x^n) and d Im(x^n), with bd>0, so they have the same sign or vanish together. Both principal roots acquire the same factor under reflection, including on the negative axis. Their quotient equals the analytic quotient of the reflected roots throughout this chart.",
        artifact: {
          degree: n,
          slopes: [b, d],
          positiveChart: direct?.assess(direct.value()).artifact ?? {},
          reflectedChart: rotated.assess(rotated.value()).artifact ?? {},
        },
      };
    },
  };
}

function productMoment(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    guards = new Map<string, F>();
  const guard = (g: F) => guards.set(JSON.stringify(g), g);
  let algebraic = false,
    degree = 0,
    monomial: F = 0,
    amplitude: F = 1,
    weight = ring.constant(1);
  const betas: F[] = [],
    arguments_: F[] = [],
    anchoredArguments: F[] = [];
  function factor(f: F, order: F): boolean {
    if (
      typeof f === "object" &&
      f.length === 3 &&
      (f[0] === "Multiply" || f[0] === "Divide") &&
      typeof order === "number" &&
      Number.isInteger(order)
    ) {
      if (f[0] === "Divide" && order < 0) guard(["NotEqual", f[2], 0]);
      return (
        factor(f[1], order) &&
        factor(f[2], f[0] === "Multiply" ? order : -order)
      );
    }
    if (
      typeof f === "object" &&
      f.length === 2 &&
      f[0] === "Sqrt" &&
      typeof order === "number" &&
      Number.isInteger(order)
    ) {
      algebraic = true;
      return factor(f[1], div(order, 2));
    }
    if (
      typeof f === "object" &&
      f.length === 3 &&
      f[0] === "Power" &&
      typeof order === "number" &&
      Number.isInteger(order) &&
      !hasX(f[2]) &&
      expand(ring, f[2])
    ) {
      if (order < 0) guard(["NotEqual", f[1], 0]);
      algebraic ||= typeof f[2] !== "number" || !Number.isInteger(f[2]);
      return factor(
        f[1],
        typeof f[2] === "number" ? order * f[2] : mul(order, f[2]),
      );
    }
    const poly = expand(ring, f);
    if (!poly || !poly.terms.length) return false;
    const degrees = [...new Set(poly.terms.map(([v]) => v[0]))],
      n = Math.max(...degrees);
    if (n > 16) return false;
    if (
      typeof order === "number" &&
      Number.isInteger(order) &&
      order > 0 &&
      n * order <= 16
    ) {
      weight = weight.mul(poly.pow(order));
      return true;
    }
    if (degrees.length === 1) {
      const coeff = polynomialFormula(coefficientX(poly, n));
      if (coeff === undefined || (typeof coeff === "number" && coeff <= 0))
        return false;
      if (typeof coeff !== "number") guard(pos(coeff));
      if (n > 1 && !(typeof order === "number" && Number.isInteger(order)))
        guard(["Less", ["Abs", mul(n, ["Im", ["Ln", "x"]])], "Pi"]);
      amplitude = mul(amplitude, pow(coeff, order));
      monomial = add(monomial, mul(n, order));
      return true;
    }
    if (
      degrees.length !== 2 ||
      !degrees.includes(0) ||
      (degree && degree !== n)
    )
      return false;
    const a = polynomialFormula(coefficientX(poly, 0)),
      b = polynomialFormula(coefficientX(poly, n));
    if (a === undefined || b === undefined || (typeof a === "number" && a <= 0))
      return false;
    if (typeof a !== "number") guard(pos(a));
    const z = div(mul(b, pow("x", n)), f);
    guard(pos(["Re", f]));
    anchoredArguments.push(div(mul(b, ["Subtract", pow("x", n), 1]), f));
    degree = n;
    betas.push(mul(-1, order));
    arguments_.push(z);
    amplitude = mul(amplitude, pow(f, order));
    return true;
  }
  if (
    !factor(input, 1) ||
    !algebraic ||
    !degree ||
    betas.length < 2 ||
    betas.length > 8 ||
    !weight.terms.length
  )
    return;
  guard(pos(["Re", "x"]));
  let sum: F = 0;
  for (const n of new Set(weight.terms.map(([v]) => v[0]))) {
    const c = polynomialFormula(coefficientX(weight, n)),
      h = add(n + 1, monomial);
    if (c === undefined) return;
    const exactOrder = scalar(h);
    if (exactOrder && exactOrder[0] <= 0n) {
      const X = pow("x", degree),
        nu = div(h, degree);
      guard(pos(["Re", X]));
      guard([
        "Less",
        ["Abs", mul(degree, ["Im", ["Ln", "x"]])],
        ["Divide", "Pi", 2],
      ]);
      for (const z of anchoredArguments) guard(["Less", ["Re", z], 1]);
      const fd: F = [
        "LauricellaFD",
        1,
        ["List", ["Subtract", 1, nu], ...betas],
        2,
        ["List", div(["Subtract", X, 1], X), ...anchoredArguments],
      ];
      sum = add(
        sum,
        mul(
          c,
          mul(
            div(["Subtract", X, 1], degree),
            mul(pow(X, ["Subtract", nu, 1]), fd),
          ),
        ),
      );
      continue;
    }
    if (!exactOrder) guard(pos(h));
    const fd: F = [
      "LauricellaFD",
      1,
      ["List", ...betas],
      add(1, div(h, degree)),
      ["List", ...arguments_],
    ];
    sum = add(sum, mul(c, mul(div(pow("x", h), h), fd)));
  }
  const value = mul(amplitude, sum),
    premises = [...guards.values()].map((g, i) => ({
      id: "euler-product-" + i,
      expression: mathExpression(g),
    }));
  return {
    method: "integrate binomial products with Euler's Lauricella moments",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["lauricella_product_moment"],
          reason:
            "The submitted Euler moment differs in its orders, arguments or monomial weight.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "Write the source integral on the radial segment from 0 to x and substitute u=1−(t/x)^n. Each factor is its endpoint value times (1−z u) with positive real part along the segment. Euler’s integral for F_D with first index 1 gives the displayed moment when h>0. For a nonpositive integer or rational h, integrate in s=t^n from 1 to x^n instead. The extra Lauricella factor then represents s^(h/n−1); the angular guard preserves the principal power and the endpoint guards keep that segment regular. Differentiating at the upper endpoint restores every polynomial term of the source.",
        artifact: {
          commonDegree: degree,
          orders: betas,
          arguments: arguments_,
          normalization:
            "zero for integrable monomials, one for singular monomials",
        },
      };
    },
  };
}
