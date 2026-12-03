// Treat real expressions independent of x as coefficients of a monic quadratic.
import type { Formula as F } from "./logarithmic.ts";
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
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const hasX = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(hasX));
export function constantQuadraticPole(input: F, parameters: readonly string[]) {
  if (
    typeof input !== "object" ||
    input[0] !== "Divide" ||
    input.length !== 3 ||
    input[1] !== 1
  )
    return;
  const atoms: F[] = [],
    guards = new Map<string, F>();
  function guard(f: F) {
    guards.set(JSON.stringify(f), f);
  }
  function valid(f: F): boolean {
    if (typeof f === "number") return Number.isSafeInteger(f);
    if (typeof f === "string") return f === "Pi" || parameters.includes(f);
    const [h, a, b] = f;
    if (["Sin", "Cos", "Negate"].includes(h)) return f.length === 2 && valid(a);
    if (
      !["Add", "Subtract", "Multiply", "Divide", "Power"].includes(h) ||
      f.length !== 3 ||
      !valid(a) ||
      !valid(b)
    )
      return false;
    if (h === "Divide") guard(["NotEqual", b, 0]);
    if (h === "Power") {
      if (!Number.isSafeInteger(b)) guard(["Greater", a, 0]);
      else if (typeof b === "number" && b <= 0) guard(["NotEqual", a, 0]);
    }
    return true;
  }
  function slots(f: F): F {
    if (typeof f !== "object") return f;
    if (!hasX(f)) {
      if (!valid(f)) return "?";
      const n = atoms.findIndex((v) => JSON.stringify(v) === JSON.stringify(f));
      return "slot" + (n === -1 ? atoms.push(f) - 1 : n);
    }
    return [f[0], ...f.slice(1).map(slots)];
  }
  const den = slots(input[2]);
  if (!atoms.length || parameters.some((p) => /^slot\d+$/.test(p))) return;
  const ring = new SparseRing(
      ["x", ...parameters, ...atoms.map((_, i) => "slot" + i)],
      "lex",
    ),
    D = expand(ring, den);
  if (
    !D ||
    D.terms[0]?.[0][0] !== 2 ||
    polynomialFormula(coefficientX(D, 2)) !== 1
  )
    return;
  function restore(f: F): F {
    if (typeof f === "string" && /^slot\d+$/.test(f))
      return atoms[Number(f.slice(4))];
    return typeof f === "object" ? [f[0], ...f.slice(1).map(restore)] : f;
  }
  const b = polynomialFormula(coefficientX(D, 1)),
    c = polynomialFormula(coefficientX(D, 0));
  if (b === undefined || c === undefined) return;
  const half = div(restore(b), 2),
    y = add("x", half),
    delta = sub(restore(c), pow(half, 2));
  guard(["NotEqual", input[2], 0]);
  const radius: F = ["Sqrt", delta],
    root: F = ["Sqrt", mul(-1, delta)];
  const ratio = div(sub(y, root), add(y, root));
  const value: F = [
    "Which",
    ["Greater", delta, 0],
    div(["Arctan", div(y, radius)], radius),
    "True",
    [
      "Which",
      ["Equal", delta, 0],
      div(-1, y),
      "True",
      div(["Ln", pow(ratio, 2)], mul(4, root)),
    ],
  ];
  const premises = [...guards.values()].map((g, i) => ({
    id: "quadratic-domain-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: "complete the square and integrate on each real pole component",
    value: () => value,
    premises,
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["quadratic_derivative"],
          reason:
            "The submitted quadratic coordinate or discriminant branches differ.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "D=y²+delta with y′=1. For delta>0 the derivative of the scaled arctangent is 1/D. A double pole contributes −1/y. For delta<0 the logarithmic derivatives of the two linear factors give 1/D, with a real squared ratio on each interval between or outside the poles.",
        artifact: { halfLinear: half, constantRemainder: delta },
      };
    },
  };
}
