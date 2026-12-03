import type { Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { pullCoordinate } from "./trig-substitution.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const op = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : op("Multiply", a, b);
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : op("Divide", a, b);
const neg = (a: Formula): Formula => ["Negate", a];
const add = (a: Formula, b: Formula): Formula => op("Add", a, b);
const sq = (a: Formula): Formula => op("Power", a, 2);
const logAbs = (a: Formula): Formula => div(["Ln", sq(a)], 2);
function logarithm(f: Formula): readonly [string, ...Formula[]] | undefined {
  if (typeof f !== "object") return;
  if (f[0] === "Ln" && f.length === 2) return f;
  for (const a of f.slice(1)) {
    const l = logarithm(a);
    if (l) return l;
  }
}
export function namedIntegral(input: Formula, parameters: readonly string[]) {
  const overX =
    typeof input === "object" &&
    input.length === 3 &&
    input[0] === "Divide" &&
    input[2] === "x";
  const core = overX ? input[1] : input;
  const squared =
    typeof core === "object" &&
    core.length === 3 &&
    core[0] === "Power" &&
    core[2] === 2;
  const F = squared ? core[1] : core;
  if (
    typeof F !== "object" ||
    F.length !== 2 ||
    (squared && F[0] !== "ExpIntegralEi")
  )
    return;
  const [head, u] = F,
    ring = new SparseRing(["x", ...parameters], "lex"),
    premises: { id: string; expression: ReturnType<typeof mathExpression> }[] =
      [];
  let slope: Formula | undefined;
  const log = overX ? logarithm(u) : undefined;
  if (overX && !log) return;
  const coordinate = log ? pullCoordinate(u, log) : u;
  const affine =
    coordinate !== undefined ? expand(ring, coordinate) : undefined;
  if (!affine || affine.terms.some(([e]) => e[0] > 1)) return;
  slope = polynomialFormula(coefficientX(affine, 1));
  if (slope === undefined) return;
  if (log) {
    const t = log[1];
    let base = t;
    if (typeof t === "object" && t[0] === "Multiply" && t.length === 3) {
      const coeff = expand(ring, t[1]);
      if (!coeff || coeff.terms.some(([e]) => e[0])) return;
      base = t[2];
    }
    const n =
      base === "x"
        ? 1
        : typeof base === "object" &&
            base[0] === "Power" &&
            base.length === 3 &&
            base[1] === "x"
          ? base[2]
          : undefined;
    const N = n === undefined ? undefined : expand(ring, n);
    if (!N || N.terms.some(([e]) => e[0])) return;
    slope = mul(slope, n!);
    premises.push(
      {
        id: "positive-log-argument",
        expression: mathExpression(op("Greater", t, 0)),
      },
      {
        id: "original-denominator",
        expression: mathExpression(op("NotEqual", "x", 0)),
      },
    );
  }
  let body: Formula;
  const product = mul(u, core),
    correction = (h: string, sign: number) =>
      add(product, sign === 1 ? [h, u] : neg([h, u]));
  switch (head) {
    case "SinIntegral":
      body = correction("Cos", 1);
      break;
    case "CosIntegral":
      body = correction("Sin", -1);
      break;
    case "SinhIntegral":
      body = correction("Cosh", -1);
      break;
    case "CoshIntegral":
      body = correction("Sinh", -1);
      break;
    case "ExpIntegralEi":
      body = squared
        ? add(
            op("Subtract", product, mul(mul(2, ["Exp", u]), F)),
            mul(2, [head, mul(2, u)]),
          )
        : correction("Exp", -1);
      break;
    case "FresnelC":
    case "FresnelS": {
      const angle = div(mul("Pi", sq(u)), 2);
      const term = div([head === "FresnelC" ? "Sin" : "Cos", angle], "Pi");
      body = add(product, head === "FresnelC" ? neg(term) : term);
      break;
    }
    case "Erf":
    case "Erfc":
    case "Erfi": {
      const term = div(
        ["Exp", head === "Erfi" ? sq(u) : neg(sq(u))],
        ["Sqrt", "Pi"],
      );
      body = add(product, head === "Erf" ? term : neg(term));
      break;
    }
    default:
      return;
  }
  if (
    head === "CosIntegral" ||
    head === "CoshIntegral" ||
    head === "ExpIntegralEi"
  )
    premises.push({
      id: "special-function-domain",
      expression: mathExpression(
        op(head === "ExpIntegralEi" ? "NotEqual" : "Greater", u, 0),
      ),
    });
  const flat = mul(overX ? logAbs("x") : "x", core);
  const value: Formula =
    typeof slope === "number"
      ? slope === 0
        ? flat
        : div(body, slope)
      : ["Which", op("Equal", slope, 0), flat, "True", div(body, slope)];
  const expected = JSON.stringify(value);
  function assess(v: Formula): Verdict {
    if (JSON.stringify(v) !== expected)
      return {
        status: "unchecked",
        open: ["special_function_primitive"],
        reason:
          "The submitted special-function primitive or chain factor differs.",
      };
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      reason:
        "Integration by parts differentiates the retained named function on its real branch. The elementary correction cancels the product-rule term. For Ei squared the remaining exponential term is canceled by twice Ei(2u). The stationary branch integrates the constant special-function value against the original differential.",
      artifact: {
        head,
        argument: u,
        degree: squared ? 2 : 1,
        innerPrimitive: body,
        chainFactor: slope,
        logarithmicDifferential: overX,
      },
    };
  }
  return {
    method: "integration by parts with a named special function",
    value: (): Formula => JSON.parse(expected),
    premises,
    assess,
  };
}
