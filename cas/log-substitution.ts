import {
  derivative,
  read,
  signs,
  Unsupported,
  type Expr,
} from "../prototypes/guided-integration/expressions.ts";
import {
  checkEqual,
  enclosure,
} from "../prototypes/guided-integration/check.ts";
import {
  format,
  one,
  times,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { literal, polynomial, type Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

export function logarithmicSubstitution(input: Formula) {
  if (typeof input !== "object" || input[0] !== "Divide" || input.length !== 3)
    return;
  let n: Expr, g: Expr;
  try {
    n = read(input[1], "x");
    g = read(input[2], "x");
    signs(n);
    signs(g);
  } catch (e) {
    if (e instanceof Unsupported) return;
    throw e;
  }
  if (
    !JSON.stringify(g).includes('"x"') ||
    JSON.stringify(input).includes('"C"')
  )
    return;
  if (checkEqual(g,0,"x").status==="proven") return;
  const dg = derivative(g, "x");
  const coefficients = new Set([1, -1]);
  function collect(f: Expr) {
    if (typeof f === "number" && f !== 0) {
      coefficients.add(f);
      coefficients.add(-f);
    }
    if (typeof f === "object") f.slice(1).forEach(collect);
  }
  collect(n);
  const k = [...coefficients].find(
    (c) => checkEqual(n, ["Multiply", c, dg], "x").status === "proven",
  );
  if (k === undefined) return;
  const globallyNonzero = (signs(g) & 2) === 0;
  const value = (): Formula => [
    "Multiply",
    literal(rational(BigInt(k), 2n))!,
    ["Ln", ["Power", g, 2]],
  ];
  function assess(candidate: Formula): Verdict {
    const unchecked = (): Verdict => ({
      status: "unchecked",
      reason:
        "The candidate's real logarithm or its differential identity has an open obligation",
      open: ["definedness_and_derivative"],
    });
    // Read the candidate's actual multiplier and inner expression independently.
    let scale: Rational = one,
      f = candidate;
    while (typeof f === "object") {
      if (f[0] === "Negate" && f.length === 2) {
        scale = times(scale, [-1n, 1n]);
        f = f[1];
        continue;
      }
      if (f[0] === "Multiply" && f.length === 3) {
        const i = polynomial(f[1])?.length === 1 ? 1 : 2;
        const c = polynomial(f[i]);
        if (c?.length !== 1) break;
        scale = times(scale, c[0]);
        f = f[3 - i];
        continue;
      }
      if (f[0] === "Divide" && f.length === 3) {
        const c = polynomial(f[2]);
        if (c?.length !== 1 || !c[0][0]) break;
        scale = times(scale, rational(c[0][1], c[0][0]));
        f = f[1];
        continue;
      }
      break;
    }
    if (typeof f !== "object" || f[0] !== "Ln" || f.length !== 2)
      return unchecked();
    const a = f[1],
      abs = typeof a === "object" && a[0] === "Abs" && a.length === 2;
    const square =
      typeof a === "object" && a[0] === "Power" && a.length === 3 && a[2] === 2;
    let inner: Expr;
    try {
      inner = read(abs || square ? a[1] : a, "x");
      signs(inner);
    } catch (e) {
      if (e instanceof Unsupported) return unchecked();
      throw e;
    }
    if (JSON.stringify(inner).includes('"C"')) return unchecked();
    if (checkEqual(inner, g, "x").status !== "proven") return unchecked();
    if (!square && !abs && signs(inner) !== 4) {
      for (const x of [0, -1, 1]) {
        const bound = enclosure(inner, { x });
        if (bound && bound[1][0] < 0n)
          return {
            status: "refuted",
            reason:
              "The real logarithm has a negative argument at a regular point of the integrand",
            point: { x: { numerator: String(x), denominator: "1" } },
            artifact: { logArgument: bound.map(format) },
          };
      }
      return unchecked();
    }
    const weight = literal(square ? times(scale, [2n, 1n]) : scale);
    if (weight === undefined) return unchecked();
    const product: Expr = [
      "Multiply",
      read(weight, "x"),
      derivative(inner, "x"),
    ];
    const comparison = checkEqual(n, product, "x");
    if (comparison.status === "refuted") {
      const x = comparison.point.x,
        b = enclosure(g, { x });
      if (b && b[0][0] * b[1][0] > 0n)
        return {
          status: "refuted",
          reason:
            "After clearing the nonzero denominator the two numerators differ",
          point: { x: { numerator: String(x), denominator: "1" } },
          artifact: {
            denominatorAtPoint: b.map(format),
            input: comparison.before,
            derivative: comparison.after,
          },
        };
    }
    if (comparison.status !== "proven") return unchecked();
    return {
      status: "proven",
      used: globallyNonzero ? [] : ["denominator-nonzero"],
      reason:
        "The chain rule on the nonzero domain reduces the derivative claim to the exact numerator identity.",
      artifact: {
        positiveLogArgument: a,
        clearedDerivative: product,
        domain: ["NotEqual", g, 0],
        constants: "one independent constant per connected component",
      },
    };
  }
  return { denominator: g, globallyNonzero, value, assess };
}
