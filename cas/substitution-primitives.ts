import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  differentiateAxis,
  expand,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { scalar } from "./local-limits.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import {
  format,
  one,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const add = (a: Formula, b: Formula): Formula => ["Add", a, b],
  sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b],
  div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const pow = (a: Formula, n: Formula): Formula => ["Power", a, n],
  neg = (a: Formula): Formula => ["Negate", a];
const root = (a: Formula): Formula => ["Sqrt", a],
  atan = (a: Formula): Formula => ["Arctan", a],
  ln = (a: Formula): Formula => ["Ln", a];
type Atom = [slot: string, expression: Formula, clearedDerivative: Formula];
type Chart = {
  input: Formula;
  value: Formula;
  method: string;
  change: Formula;
  domain: string;
  atoms: Atom[];
  target: Formula;
  squares?: [string, Formula][];
  domainConditions?: [string, Formula][];
};
const x = "x",
  x2 = pow(x, 2),
  x4 = pow(x, 4),
  r = root(2),
  t = "T",
  T2 = pow(t, 2),
  T4 = pow(t, 4);
const charts: Chart[] = [];
{
  const u = root(["Tan", x]),
    qp = (t: Formula, op: typeof add) => add(op(pow(t, 2), mul(r, t)), 1);
  const P = qp(u, add),
    M = qp(u, sub),
    p = add(add(T2, mul("R", t)), 1),
    m = add(sub(T2, mul("R", t)), 1);
  const A = atan(add(mul(r, u), 1)),
    B = atan(sub(mul(r, u), 1));
  charts.push({
    input: u,
    method:
      "substitute the square root of the tangent and split two real quadratics",
    change: u,
    domain:
      "On each component tan(x)≥0 with cos(x)≠0, t=√tan(x) gives dx=2t dt/(1+t⁴). Both quadratics are sums of a square and 1/2. The primitive has one-sided derivative zero at t=0 by continuity of the integrand.",
    value: add(mul(div(r, 4), sub(ln(M), ln(P))), mul(div(r, 2), add(A, B))),
    atoms: [
      ["T", u, add(1, T4)],
      ["R", r, 0],
      ["LP", ln(P), mul(add(mul(2, t), "R"), m)],
      ["LM", ln(M), mul(sub(mul(2, t), "R"), p)],
      ["AP", A, div(mul("R", m), 2)],
      ["AM", B, div(mul("R", p), 2)],
    ],
    squares: [["R", 2]],
    target: mul(2, T2),
  });
}
{
  const base = add(1, x4),
    fourth = pow(base, div(1, 4)),
    u = div(x, fourth),
    a = atan(u),
    l = ln(add(1, u)),
    m = ln(sub(1, u));
  charts.push({
    input: div(1, fourth),
    method:
      "substitute x divided by the positive fourth root and integrate partial fractions",
    change: u,
    domain:
      "The fourth root is positive on ℝ. t=x/(1+x⁴)^(1/4) has derivative (1+x⁴)^(-5/4), satisfies |t|<1 and transforms the differential to dt/(1−t⁴). Both logarithm arguments are positive.",
    value: add(div(a, 2), div(sub(l, m), 4)),
    atoms: [
      ["T", u, sub(1, T4)],
      ["A", a, sub(1, T2)],
      ["L", l, mul(sub(1, t), add(1, T2))],
      ["M", m, neg(mul(add(1, t), add(1, T2)))],
    ],
    target: 1,
  });
}
{
  const a = add(x2, 1),
    s = root(add(x4, 1)),
    u = div(mul(r, x), a),
    arc: Formula = ["Arcsin", u];
  charts.push({
    input: div(sub(x2, 1), mul(a, s)),
    value: mul(div(neg(r), 2), arc),
    method: "recognize an inverse sine after a rational substitution",
    change: u,
    domain:
      "On ℝ, 1−u²=(1+x⁴)/(1+x²)²>0. The positive square root is √(1+x⁴)/(1+x²), so the inverse sine is smooth everywhere.",
    atoms: [
      ["X", x, mul(add(pow("X", 2), 1), "S")],
      ["S", s, mul(mul(2, pow("X", 3)), add(pow("X", 2), 1))],
      ["R", r, 0],
      ["A", arc, mul("R", sub(1, pow("X", 2)))],
    ],
    squares: [
      ["R", 2],
      ["S", add(pow("X", 4), 1)],
    ],
    target: sub(pow("X", 2), 1),
  });
}
{
  const a: Formula = ["Arcsin", x],
    h = root(sub(1, x2));
  const value = sub(
    add(
      div(mul(pow(x, 3), pow(a, 2)), 3),
      mul(div(2, 3), mul(a, sub(h, div(pow(h, 3), 3)))),
    ),
    add(div(mul(4, x), 9), div(mul(2, pow(x, 3)), 27)),
  );
  charts.push({
    input: mul(x2, pow(a, 2)),
    value,
    method: "integrate by parts twice with the inverse sine",
    change: a,
    domain:
      "On −1<x<1, √(1−x²)>0. Continuity of the primitive and integrand up to both endpoints extends its derivative there in the one-sided sense.",
    atoms: [
      ["X", x, "H"],
      ["H", h, neg("X")],
      ["A", a, 1],
    ],
    squares: [["H", sub(1, pow("X", 2))]],
    target: mul("H", mul(pow("X", 2), pow("A", 2))),
  });
}
{
  const a: Formula = ["Erf", x],
    e: Formula = ["Exp", neg(x2)],
    b: Formula = ["Erf", mul(r, x)],
    p = div(1, root("Pi"));
  charts.push({
    input: pow(a, 2),
    value: sub(
      add(mul(x, pow(a, 2)), mul(mul(2, p), mul(a, e))),
      mul(mul(r, p), b),
    ),
    method: "integrate by parts and scale the Gaussian in the error function",
    change: mul(r, x),
    domain:
      "The error function and Gaussian are smooth on ℝ. The derivative of erf(x) is 2 exp(−x²)/√π. Scaling by √2 replaces the Gaussian by its square.",
    atoms: [
      ["X", x, 1],
      ["A", a, mul(mul(2, "P"), "E")],
      ["E", e, mul(mul(-2, "X"), "E")],
      ["B", b, mul(mul(mul(2, "R"), "P"), pow("E", 2))],
      ["R", r, 0],
      ["P", p, 0],
    ],
    squares: [["R", 2]],
    target: pow("A", 2),
  });
}
// With t = sqrt(x), the differential is 2t dt. Integration by parts
// leaves two elementary terms, including for the hyperbolic functions.
for (const [head, comp, ds, dc] of [
  ["Sin", "Cos", 1, -1],
  ["Cos", "Sin", -1, 1],
  ["Sinh", "Cosh", 1, 1],
  ["Cosh", "Sinh", 1, 1],
] as const) {
  const u = root(x),
    f: Formula = [head, u],
    g: Formula = [comp, u];
  charts.push({
    input: f,
    change: u,
    method: "square-root substitution and integration by parts",
    domain:
      "For x>0 substitute t=√x and differentiate with respect to t. Both the primitive and integrand extend continuously to x=0, giving the right derivative there.",
    value: sub(mul(2 * dc, mul(u, g)), mul(2 * dc * ds, f)),
    atoms: [
      ["T", u, 1],
      ["F", f, mul(ds, "G")],
      ["G", g, mul(dc, "F")],
    ],
    target: mul(2, mul("T", "F")),
  });
}
const lookup = new Map(charts.map((c) => [JSON.stringify(c.input), c]));
// Finite differential charts for elementary logarithmic and quadratic radicals.
// Each atom carries its derivative multiplied by one common positive or nonzero factor.
function elementaryChart(input: Formula): Chart | undefined {
  const log = ln(x),
    same = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);
  const xPositive: [string, Formula] = ["log-positive", ["Greater", x, 0]];
  if (typeof input !== "object") return;
  if ((input.length === 3 && input[0] === "Multiply") || same(input, log)) {
    const parts = same(input, log) ? [log, 1] : input.slice(1);
    const i = parts.findIndex((p) => same(p, log)),
      w = parts[1 - i];
    const n =
      w === 1
        ? 0
        : w === x
          ? 1
          : typeof w === "object" &&
              w[0] === "Power" &&
              w.length === 3 &&
              w[1] === x
            ? w[2]
            : undefined;
    if (
      i >= 0 &&
      typeof n === "number" &&
      Number.isInteger(n) &&
      n >= 0 &&
      n <= 48
    ) {
      const k = n + 1;
      return {
        input,
        value: mul(div(k === 1 ? x : pow(x, k), k), sub(log, div(1, k))),
        method: "integration by parts with a logarithm",
        change: log,
        domain:
          "On x>0 the logarithm is smooth and x times its derivative is one.",
        domainConditions: [xPositive],
        atoms: [
          ["X", x, "X"],
          ["L", log, 1],
        ],
        target: mul(pow("X", k), "L"),
      };
    }
  }
  if (same(input, div(1, mul(x, log))) || same(input, div(1, mul(log, x)))) {
    const inner: Formula = ["Abs", log],
      outer = ln(inner);
    return {
      input,
      value: outer,
      method: "logarithmic substitution on both real intervals",
      change: log,
      domain:
        "On (0,1) and (1,∞), x·ln(x) is nonzero and the derivative of ln|ln(x)| is 1/(x·ln(x)).",
      domainConditions: [xPositive, ["log-nonzero", ["NotEqual", log, 0]]],
      atoms: [
        ["X", x, mul("X", "L")],
        ["L", log, "L"],
        ["A", outer, 1],
      ],
      target: 1,
    };
  }
  const reciprocal =
    input[0] === "Divide" && input.length === 3 && input[1] === 1;
  const h = reciprocal ? input[2] : input;
  if (typeof h !== "object" || h[0] !== "Sqrt" || h.length !== 2) return;
  const base = h[1];
  if (typeof base !== "object" || base[0] !== "Add" || base.length !== 3)
    return;
  const c = same(base[1], x2)
    ? base[2]
    : same(base[2], x2)
      ? base[1]
      : undefined;
  if (typeof c !== "number" || !Number.isSafeInteger(c) || c <= 0) return;
  const l = ln(add(x, h));
  const atoms: Atom[] = [
    ["X", x, "R"],
    ["R", h, "X"],
    ["L", l, 1],
  ];
  // A second primitive of 1/R is asinh(x/sqrt(c)). Read the actual spelling
  // used by both supported MathJSON producers when sqrt(c) is an integer.
  const a = Math.sqrt(c);
  if (Number.isSafeInteger(a)) {
    const arg = a === 1 ? x : mul(div(1, a), x);
    atoms.push(["A", ["Arsinh", arg], 1], ["B", ["Arcsinh", arg], 1]);
  }
  return {
    input,
    value: reciprocal ? l : div(add(mul(x, h), mul(c, l)), 2),
    method: "Euler substitution for a positive quadratic radical",
    change: add(x, h),
    domain:
      "The positive square root R satisfies R>|x| on the real line. Thus x+R is positive and R times the derivative of ln(x+R) equals one.",
    atoms,
    squares: [["R", add(pow("X", 2), c)]],
    target: reciprocal ? 1 : pow("R", 2),
  };
}
const lookupChart = (f: Formula) =>
  lookup.get(JSON.stringify(f)) ?? elementaryChart(f);
export function substitutionPrimitive(input: Formula) {
  let chart = lookupChart(input),
    weight: Rational = one;
  if (
    !chart &&
    typeof input === "object" &&
    input[0] === "Multiply" &&
    input.length === 3
  ) {
    for (const [a, b] of [
      [input[1], input[2]],
      [input[2], input[1]],
    ]) {
      const q = scalar(a),
        c = lookupChart(b);
      if (q && c) {
        weight = q;
        chart = c;
        break;
      }
    }
  }
  if (!chart) return;
  const { atoms, method, change, domain } = chart,
    ring = new SparseRing(
      atoms.map(([k]) => k),
      "lex",
    );
  const names = new Map(atoms.map(([k, f]) => [JSON.stringify(f), k]));
  const diffs = atoms.map((a) => expand(ring, a[2])!),
    target = expand(ring, chart.target)!.scale(weight);
  const squares = (chart.squares ?? []).map(([v, f]) => ({
    axis: ring.variables.indexOf(v),
    square: expand(ring, f)!,
  }));
  const value =
    format(weight) === "1"
      ? chart.value
      : mul(numberValue(weight), chart.value);
  function assess(submitted: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted primitive needs an exact derivative identity on the original real domain.",
      open: ["substitution_derivative_and_domain"],
    };
    const p = expand(ring, renameAtoms(translate(submitted), names));
    if (!p) return open;
    try {
      let residual = diffs
        .reduce(
          (s, d, i) => s.add(differentiateAxis(p, i).mul(d)),
          ring.constant(0),
        )
        .sub(target);
      for (const { axis, square } of squares) {
        let next = ring.constant(0);
        for (const [e, c] of residual.terms) {
          const v = [...e];
          v[axis] %= 2;
          next = next.add(
            new SparsePolynomial(ring, [[v, c]]).mul(
              square.pow(Math.floor(e[axis] / 2)),
            ),
          );
        }
        residual = next;
      }
      if (residual.terms.length) return open;
      return {
        status: "proven",
        ...(chart!.domainConditions
          ? { used: chart!.domainConditions.map(([id]) => id) }
          : {}),
        reason:
          domain +
          " Differentiation of the submitted expression gives the transformed integrand after exact polynomial reduction.",
        artifact: {
          substitution: change,
          atoms: atoms.map(([name, expression, clearedDerivative]) => ({
            name,
            expression,
            clearedDerivative,
          })),
          squares: chart!.squares ?? [],
          transformedTarget: target.toJSON(),
          residual: 0,
          constants: "one per connected component",
        },
      };
    } catch (e) {
      if (e instanceof RangeError) return open;
      throw e;
    }
  }
  return {
    method,
    value: () => value,
    assess,
    premises: (chart.domainConditions ?? []).map(([id, f]) => ({
      id,
      expression: mathExpression(f),
    })),
  };
}
