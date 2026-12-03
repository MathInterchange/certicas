import { scalar } from "./local-limits.ts";
import { gcdPoly } from "../prototypes/polynomial-factorization/polynomial.ts";
import { polynomialDerivative } from "./hermite-rational.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import type { Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const depends = (f: F, v: string): boolean =>
  f === v || (typeof f === "object" && f.slice(1).some((x) => depends(x, v)));
const list = (f: F): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === "List";
const square = (u: F): F => ["Power", u, 2];

// Derivatives with respect to the argument; variable parameters are outside these rules.
export function specialDerivative(command: F) {
  if (
    typeof command !== "object" ||
    command.length !== 3 ||
    command[0] !== "D" ||
    typeof command[2] !== "string"
  )
    return;
  const source = structuredClone(command[1]),
    variable = command[2];
  if (typeof source !== "object") return;
  const guards: F[] = [];
  let special = false;
  function derivative(f: F): F | undefined {
    if (!depends(f, variable)) return 0;
    if (f === variable) return 1;
    if (typeof f !== "object") return;
    const [op, u, v, z] = f;
    if (
      op === "RootSum" &&
      f.length === 3 &&
      list(u) &&
      u.length >= 3 &&
      u.length <= 18 &&
      typeof v === "object" &&
      v[0] === "Function" &&
      v.length === 3 &&
      typeof v[2] === "string" &&
      v[2] !== variable
    ) {
      const coeffs = u.slice(1).map(scalar);
      if (
        !coeffs.every((c) => c !== undefined) ||
        !coeffs.at(-1)![0] ||
        gcdPoly(coeffs, polynomialDerivative(coeffs)).length !== 1
      )
        return;
      const B = derivative(v[1]);
      if (B === undefined) return;
      special = true;
      return ["RootSum", u, ["Function", B, v[2]]];
    }
    if (
      (op === "EllipticF" || op === "EllipticE") &&
      f.length === 3 &&
      !depends(v, variable)
    ) {
      const d = derivative(u);
      if (d === undefined) return;
      special = true;
      const root: F = ["Sqrt", sub(1, mul(v, square(["Sin", u])))];
      return op === "EllipticF" ? div(d, root) : mul(root, d);
    }
    if (
      op === "Polygamma" &&
      f.length === 3 &&
      typeof u === "number" &&
      Number.isSafeInteger(u) &&
      u >= 0 &&
      u < 256
    ) {
      const d = derivative(v);
      if (d === undefined) return;
      special = true;
      return mul(d, ["Polygamma", u + 1, v]);
    }
    if (
      op === "HypergeometricPFQ" &&
      f.length === 4 &&
      list(u) &&
      list(v) &&
      u.length <= v.length + 1 &&
      u.length <= 9 &&
      v.length <= 9
    ) {
      if ([...u.slice(1), ...v.slice(1)].some((a) => depends(a, variable)))
        return;
      if (
        v.slice(1).some((b) => {
          const q = scalar(b);
          return !q || q[0] <= 0n;
        })
      )
        return;
      const d = derivative(z);
      if (d === undefined) return;
      special = true;
      const product = (a: F[]) => a.reduce<F>((p, x) => mul(p, x), 1),
        shift = (a: F): F => add(a, 1);
      return mul(
        d,
        mul(div(product(u.slice(1)), product(v.slice(1))), [
          "HypergeometricPFQ",
          ["List", ...u.slice(1).map(shift)],
          ["List", ...v.slice(1).map(shift)],
          z,
        ]),
      );
    }
    if (op === "LogarithmicIntegral" && f.length === 2) {
      const d = derivative(u);
      if (d === undefined) return;
      special = true;
      return div(d, ["Ln", u]);
    }
    if (f.length === 2) {
      const d = derivative(u);
      if (d === undefined) return;
      if (op === "Ln") return div(d, u);
      if (op === "Sin") return mul(["Cos", u], d);
      if (op === "Cos") return mul(-1, mul(["Sin", u], d));
      if (op === "Exp") return mul(f, d);
      if (op === "Sqrt") return div(d, mul(2, f));
      if (op === "Negate") return mul(-1, d);
      return;
    }
    if (f.length !== 3) return;
    const a = derivative(u),
      b = derivative(v);
    if (a === undefined || b === undefined) return;
    if (op === "Power" && typeof v === "number" && Number.isSafeInteger(v))
      return mul(mul(v, ["Power", u, v - 1]), a);
    if (op === "Add") return add(a, b);
    if (op === "Subtract") return sub(a, b);
    if (op === "Multiply") return add(mul(a, v), mul(u, b));
    if (op === "Divide") return div(sub(mul(a, v), mul(u, b)), square(v));
  }
  const value = derivative(source);
  if (!special || value === undefined) return;
  guards.push(
    ["HolomorphicExpression", source, variable],
    ["HolomorphicExpression", value, variable],
  );
  const premises = guards.map((g, i) => ({
    id: "analytic-sheet-" + i,
    expression: mathExpression(g),
  }));
  const expected = JSON.stringify(value);
  const method =
    "differentiate special functions on the common regular principal sheet";
  return {
    value: structuredClone(value),
    method,
    premises,
    assess(v: F): Verdict {
      if (JSON.stringify(v) !== expected)
        return {
          status: "unchecked",
          open: ["special_function_derivative"],
          reason: "The submitted derivative differs from the checked rule.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The endpoint integrand gives the Legendre amplitude derivative. Differentiating the hypergeometric coefficients shifts each fixed parameter by one. The next polygamma is the derivative by definition. For a finite sum over fixed distinct algebraic roots, differentiation acts on its summand. The chain and product rules apply on the common analytic chart.",
        artifact: { variable, source: structuredClone(source) },
      };
    },
  };
}
