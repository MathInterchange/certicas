// Products of logarithms are parameter derivatives of Euler's Lauricella F_D.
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
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const pow = (v: F, p: F): F => (p === 1 ? v : ["Power", v, p]);
const ln = (v: F): F => (v === 1 ? 0 : ["Ln", v]);
const pos = (v: F): F => ["Greater", v, 0];
type Axis = { at: F; z: F; order: F };
type Direction = { value: F; initial: F; coeff: Map<number, F> };
const plain = (v: F): Direction => ({ value: v, initial: v, coeff: new Map() });
function scale(v: Direction, k: F): Direction {
  return {
    value: mul(k, v.value),
    initial: mul(k, v.initial),
    coeff: new Map([...v.coeff].map(([i, c]) => [i, mul(k, c)])),
  };
}
function plus(a: Direction, b: Direction): Direction {
  const c = new Map(a.coeff);
  for (const [i, v] of b.coeff) c.set(i, add(c.get(i) ?? 0, v));
  return {
    value: add(a.value, b.value),
    initial: add(a.initial, b.initial),
    coeff: c,
  };
}

export function logEulerParameters(input: F, parameters: readonly string[]) {
  if (!JSON.stringify(input).includes('"Ln"')) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  const axes: Axis[] = [],
    indices = new Map<string, number>(),
    guards = new Map<string, F>();
  const guard = (g: F) => guards.set(JSON.stringify(g), g);
  function axis(f: F) {
    const P = expand(ring, f);
    if (!P || P.terms.some(([v]) => v[0] > 1)) return;
    const a = polynomialFormula(coefficientX(P, 0)),
      b = polynomialFormula(coefficientX(P, 1));
    if (a === undefined || b === undefined || b === 0) return;
    const key = JSON.stringify([a, b]),
      known = indices.get(key);
    if (known !== undefined) return known;
    const at = add(a, b);
    if (typeof at === "number" && at <= 0) return;
    if (typeof at !== "number") guard(pos(at));
    guard(pos(["Re", f]));
    const i = axes.length;
    indices.set(key, i);
    axes.push({ at, z: div(mul(b, sub(1, "x")), at), order: 0 });
    return i;
  }
  function logArgument(f: F): Direction | undefined {
    if (scalar(f)) {
      if (typeof f === "number" && f <= 0) return;
      if (typeof f !== "number") guard(pos(f));
      return plain(ln(f));
    }
    const i = axis(f);
    if (i !== undefined)
      return {
        value: ln(f),
        initial: ln(axes[i].at),
        coeff: new Map([[i, 1]]),
      };
    if (typeof f !== "object" || f.length !== 3) return;
    let v: Direction | undefined;
    if (f[0] === "Power" && scalar(f[2])) {
      const inner = logArgument(f[1]);
      if (inner) v = scale(inner, f[2]);
    } else if (f[0] === "Multiply" || f[0] === "Divide") {
      const a = logArgument(f[1]),
        b = logArgument(f[2]);
      if (a && b) v = plus(a, f[0] === "Multiply" ? b : scale(b, -1));
    }
    if (v) guard(["Less", ["Abs", ["Im", v.value]], "Pi"]);
    return v;
  }
  function logarithm(f: F): Direction | undefined {
    if (typeof f !== "object") return;
    if (f[0] === "Ln" && f.length === 2) return logArgument(f[1]);
    if (f.length === 3 && (f[0] === "Multiply" || f[0] === "Add")) {
      for (const [a, b] of [
        [f[1], f[2]],
        [f[2], f[1]],
      ])
        if (scalar(a)) {
          const v = logarithm(b);
          if (v) return f[0] === "Add" ? plus(plain(a), v) : scale(v, a);
        }
    }
  }
  let factor: F = 1;
  const directions: { d: Direction; k: F }[] = [];
  function collect(f: F, order: F, reciprocal = false): boolean {
    if (
      typeof f === "object" &&
      (f[0] === "Multiply" || f[0] === "Divide") &&
      f.length === 3 &&
      typeof order === "number" &&
      Number.isSafeInteger(order)
    ) {
      if (f[0] === "Divide" && order < 0) guard(["NotEqual", f[2], 0]);
      return (
        collect(f[1], order, reciprocal) &&
        collect(
          f[2],
          f[0] === "Divide" ? -order : order,
          reciprocal || f[0] === "Divide",
        )
      );
    }
    if (
      typeof f === "object" &&
      f.length === 3 &&
      f[0] === "Power" &&
      scalar(f[2]) &&
      typeof order === "number" &&
      Number.isSafeInteger(order)
    ) {
      if (order < 0) guard(["NotEqual", f[1], 0]);
      return collect(
        f[1],
        typeof f[2] === "number" ? order * f[2] : mul(order, f[2]),
        reciprocal || (typeof f[2] === "number" && f[2] < 0),
      );
    }
    if (
      typeof f === "object" &&
      f[0] === "Sqrt" &&
      f.length === 2 &&
      typeof order === "number" &&
      Number.isSafeInteger(order)
    )
      return collect(f[1], div(order, 2), reciprocal);
    const d = logarithm(f);
    if (d) {
      const known = rationalConstant(order);
      if (known) {
        if (known[0] < 0n || known[0] % known[1] !== 0n) return false;
      } else
        guard([
          "And",
          ["Element", order, "Integers"],
          ["GreaterEqual", order, 0],
        ]);
      if (reciprocal) guard(["NotEqual", f, 0]);
      directions.push({ d, k: order });
      return true;
    }
    if (scalar(f)) {
      if (typeof f === "number" && f <= 0) return false;
      if (typeof f !== "number") guard(pos(f));
      factor = mul(factor, pow(f, order));
      return true;
    }
    const i = axis(f);
    if (i === undefined) return false;
    axes[i].order = add(axes[i].order, order);
    factor = mul(factor, pow(axes[i].at, order));
    return true;
  }
  if (
    !collect(input, 1) ||
    !directions.length ||
    !axes.length ||
    axes.length > 12 ||
    directions.length > 5
  )
    return;
  const value = mul(mul(factor, sub("x", 1)), [
    "LauricellaParameterDerivative",
    ["List", ...axes.map((v) => v.order)],
    ["List", ...axes.map((v) => v.z)],
    [
      "List",
      ...directions.map(({ d, k }): F => [
        "List",
        k,
        d.initial,
        ["List", ...axes.map((_, i) => d.coeff.get(i) ?? 0)],
      ]),
    ],
  ]);
  const premises = [...guards.values()].map((g, i) => ({
    id: "logarithmic-euler-" + i,
    expression: mathExpression(g),
  }));
  return {
    method:
      "integrate logarithmic products by differentiating Lauricella parameters",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (JSON.stringify(v) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["lauricella_directional_derivatives"],
          reason:
            "The submitted affine factors, parameter directions or differentiation orders differ.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "Normalize every affine factor on the segment from 1 to x. In Euler’s F_D(1;b;2;z), differentiating the negative shape parameters generates their principal logarithms. The exponential in each auxiliary parameter supplies that logarithm’s anchor value and offset. The stated integer derivatives reproduce every logarithmic power. The regular segment permits differentiation under the Euler integral. The endpoint winding tests identify the resulting log sums with the original principal expressions.",
        artifact: {
          anchor: 1,
          coefficientDirections: directions.length,
          affineFactors: axes.length,
        },
      };
    },
  };
}
