import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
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
import { polynomialEuler } from "./polynomial-euler.ts";
import { eulerLogChart } from "./euler-log-chart.ts";
import { eulerPowerCoordinate } from "./euler-power-coordinate.ts";
import { mathExpression } from "./mathjson.ts";
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const square = (f: F): F => ["Power", f, 2];
const realPos = (u: F): F => ["Greater", ["Re", u], 0];
function* nodes(f: F): Generator<readonly [string, ...F[]]> {
  if (typeof f === "object") {
    yield f;
    for (const t of f.slice(1)) yield* nodes(t);
  }
}
function terms(f: F): F[] {
  if ((is(f, "Add") || is(f, "Subtract")) && f.length === 3)
    return [
      ...terms(f[1]),
      ...terms(f[2]).map((t) => (is(f, "Subtract") ? mul(-1, t) : t)),
    ];
  if (is(f, "Divide") && f.length === 3)
    return terms(f[1]).map((t) => div(t, f[2]));
  return [f];
}
export function eulerWavePullback(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    node = [...nodes(input)].find(
      (n) =>
        ["Arcsinh", "Sin", "Cos", "Coth", "Sech"].includes(n[0]) &&
        n.length === 2,
    );
  let t: F = "x",
    J: F = 1,
    transformed = input;
  const guards: F[] = [];
  let method = "distribute a polynomial numerator in a power coordinate";
  if (node) {
    const phase = node[1],
      P = expand(ring, phase);
    if (!P || P.terms.some(([v]) => v[0] > 1)) return;
    const a = polynomialFormula(coefficientX(P, 0)),
      b = polynomialFormula(coefficientX(P, 1));
    if (a === undefined || b === undefined || b === 0) return;
    guards.push(["NotEqual", b, 0]);
    const z: F = "x",
      q = add(1, z),
      q2 = square(q),
      sum = add(1, square(z));
    let x: F, rational: F, convertPhase: F;
    if (node[0] === "Sin" || node[0] === "Cos") {
      t = ["Tan", div(phase, 2)];
      convertPhase = mul(2, ["Arctan", z]);
      x = div(sub(convertPhase, a), b);
      rational =
        node[0] === "Sin" ? div(mul(2, z), sum) : div(sub(1, square(z)), sum);
      J = div(2, mul(b, sum));
      guards.push(["Less", ["Abs", ["Re", phase]], "Pi"]);
      method = "rationalize a circular wave by the tangent half-angle";
    } else if (node[0] === "Arcsinh") {
      t = sub(["Exp", node], 1);
      rational = ["Ln", q];
      convertPhase = div(mul(z, add(2, z)), mul(2, q));
      x = div(sub(convertPhase, a), b);
      J = div(add(q2, 1), mul(mul(2, b), q2));
      guards.push(realPos(phase), realPos(add(1, t)));
      method =
        "rationalize inverse hyperbolic sine by its exponential coordinate";
    } else {
      t = sub(["Exp", phase], 1);
      convertPhase = ["Ln", q];
      x = div(sub(convertPhase, a), b);
      rational =
        node[0] === "Coth"
          ? div(add(q2, 1), sub(q2, 1))
          : div(mul(2, q), add(1, q2));
      J = div(1, mul(b, q));
      guards.push(["Less", ["Abs", ["Im", phase]], "Pi"]);
      method = "rationalize an affine hyperbolic wave by its exponential";
    }
    function pull(f: F): F {
      if (same(f, node!)) return rational;
      if (same(f, phase)) return convertPhase;
      if (f === "x") return x;
      if (typeof f !== "object") return f;
      const args = f.slice(1).map(pull);
      if (is(f, "Arccoth") && args.length === 1) {
        const y = args[0];
        guards.push(["Less", ["Re", f[1]], -1]);
        return div(sub(["Ln", sub(-1, y)], ["Ln", sub(1, y)]), 2);
      }
      return [f[0], ...args];
    }
    transformed = pull(input);
  }
  const pieces = terms(transformed);
  if ((!node && pieces.length < 2) || pieces.length > 8) return;
  const restore = (u: F): F =>
    u === "x"
      ? t
      : typeof u !== "object"
        ? u
        : [u[0], ...u.slice(1).map(restore)];
  let value: F = 0;
  const receipts: unknown[] = [];
  for (const p of pieces) {
    const arg = mul(J, p),
      s =
        polynomialEuler(arg, parameters) ??
        eulerLogChart(arg, parameters, true) ??
        eulerPowerCoordinate(arg, parameters);
    if (!s || !s.complexVariable) return;
    const v = s.value(),
      receipt = s.assess(v);
    if (receipt.status !== "proven") return;
    receipts.push(receipt.artifact);
    value = add(value, restore(v));
    for (const g of s.premises)
      guards.push(restore(JSON.parse(g.expression.source.text)));
  }
  const premises = [
    ...new Map(guards.map((g) => [JSON.stringify(g), g])).values(),
  ].map((g, i) => ({
    id: "euler-pullback-" + i,
    expression: mathExpression(g),
  }));
  return {
    method,
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (!same(v, value))
        return {
          status: "unchecked",
          open: ["rational_wave_coordinate_and_jacobian"],
          reason: "The composed Euler blocks or differential differ.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Each transformed summand has a checked grouped Euler primitive. Substitution uses the displayed inverse-coordinate Jacobian, with the principal logarithms on the declared sheets. Linearity and the chain rule give the original differential on their common domain.",
        artifact: { coordinate: t, jacobian: J, transformed, receipts },
      };
    },
  };
}
