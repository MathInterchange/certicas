// Rationalize y²=Q(x) by a line through a rational point (h,k), k>0.
import {
  add,
  multiply,
  evaluate,
  format,
  times,
  plus,
  one,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import { polynomial, numberValue, type Formula } from "./logarithmic.ts";
import { realHalfPower } from "./quadratic-radical.ts";
import {
  T,
  constant,
  sum,
  product,
  negative,
  power,
  quotient,
  type Fraction,
} from "./rational-coordinate.ts";
import {
  hermiteRational,
  normalizeFraction,
  polynomialAt,
  polynomialDerivative,
  subtractPolynomial,
} from "./hermite-rational.ts";
import { pushCoordinate } from "./trig-substitution.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

export function eulerCoordinate(input: Formula) {
  function radical(f: Formula): Formula | undefined {
    if (typeof f !== "object") return;
    const q = realHalfPower(f);
    if (q) return q.Q;
    for (const a of f.slice(1)) {
      const found = radical(a);
      if (found !== undefined) return found;
    }
  }
  const base = radical(input);
  if (base === undefined) return;
  const Q = polynomial(base);
  if (!Q || Q.length !== 3) return;
  const [c, b, a] = Q;
  if (!plus(times(b, b), times([-4n, 1n], times(a, c)))[0]) return;
  let point: { h: bigint; k: Rational } | undefined;
  for (const h of [0n, 1n, -1n, 2n, -2n, 3n, -3n, 4n, -4n]) {
    const k = rationalSquareRoot(evaluate(Q, h));
    if (k && k[0] > 0n) {
      point = { h, k };
      break;
    }
  }
  if (!point) return;
  const { h, k } = point,
    slope = evaluate(polynomialDerivative(Q), h);
  const K: Fraction = [[k], [one]];
  const displacement = normalizeFraction(
    [slope, times([-2n, 1n], k)],
    [[-a[0], a[1]], zero, one],
  );
  const X = sum(constant(h), displacement),
    Y = sum(K, product(T, displacement));
  const conic = sum(product(X, sum(product(X, [[a], [one]]), [[b], [one]])), [
    [c],
    [one],
  ]);
  if (sum(power(Y, 2), negative(conic))[0].some((q) => q[0])) return;

  const holes = new Map<string, Formula>();
  function nonzero(f: Formula) {
    if (typeof f !== "number") holes.set(JSON.stringify(f), ["NotEqual", f, 0]);
  }
  function pull(f: Formula): Fraction | undefined {
    if (f === "x") return X;
    if (typeof f === "number")
      return Number.isSafeInteger(f) ? constant(BigInt(f)) : undefined;
    if (typeof f !== "object") return;
    const q = realHalfPower(f);
    if (q) {
      if (
        JSON.stringify(q.Q) !== JSON.stringify(base) ||
        Math.abs(q.twice) > 16
      )
        return;
      return power(Y, q.twice);
    }
    const l = pull(f[1]);
    if (!l) return;
    if (f[0] === "Negate" && f.length === 2) return negative(l);
    if (f.length !== 3) return;
    if (f[0] === "Power") {
      const m = f[2];
      if (
        typeof m !== "number" ||
        !Number.isSafeInteger(m) ||
        !m ||
        Math.abs(m) > 16
      )
        return;
      if (m < 0) nonzero(f[1]);
      return power(l, m);
    }
    const r = pull(f[2]);
    if (!r) return;
    if (f[0] === "Multiply") return product(l, r);
    if (f[0] === "Divide") {
      nonzero(f[2]);
      return quotient(l, r);
    }
    if (f[0] === "Add" || f[0] === "Subtract")
      return sum(l, f[0] === "Subtract" ? negative(r) : r);
  }
  const source = pull(input);
  if (!source) return;
  const [n, d] = X;
  const jacobian = normalizeFraction(
    subtractPolynomial(
      multiply(polynomialDerivative(n), d),
      multiply(n, polynomialDerivative(d)),
    ),
    multiply(d, d),
  );
  const result = hermiteRational(...product(source, jacobian));
  if (!result) return;
  // The rationalized slope is regular also at x=h on the positive-root sheet.
  const numerator = add([slope], multiply([a], [[-h, 1n], one]));
  const t: Formula = [
    "Divide",
    polynomialAt(numerator, "x"),
    ["Add", ["Sqrt", base], numberValue(k)],
  ];
  // Use a holomorphic determination for each residue. For real poles,
  // half log((t-r)^2) agrees with log|t-r| on both real components.
  function rootBranches(f: Formula): Formula {
    return typeof f === "object"
      ? [
          f[0] === "AlgebraicLogSum" ? "RealPoleLogSum" : f[0],
          ...f.slice(1).map(rootBranches),
        ]
      : f;
  }
  const value = pushCoordinate(rootBranches(result.value), t);
  const premises = [["Greater", base, 0] as Formula, ...holes.values()].map(
    (g, i) => ({
      id: i ? "original-denominator-" + i : "positive-radicand",
      expression: mathExpression(g),
    }),
  );
  return {
    method: "Euler substitution through a rational point of the conic",
    premises,
    value: () => value,
    assess(candidate: Formula): Verdict {
      if (JSON.stringify(candidate) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["euler_pullback_derivative"],
          reason:
            "The submitted value differs from the checked rational pullback.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The line through the exact rational point gives Y²=Q(X). The regular inverse slope (Q′(h)+a(x−h))/(sqrt(Q(x))+k) selects the positive sheet, including x=h. The nonzero discriminant excludes a component line. Hermite reduction verifies the source times the exact Jacobian dX/dt. Substitution back gives the original derivative wherever its denominators are defined. A real algebraic pole contributes W(r) log((t−r)²)/2, and nonreal conjugate poles contribute their paired principal logarithms. Both representatives differentiate to W(r)/(t−r).",
        artifact: {
          point: [String(h), format(k)],
          Q: Q.map(format),
          X: X.map((p) => p.map(format)),
          Y: Y.map((p) => p.map(format)),
          jacobian: jacobian.map((p) => p.map(format)),
          hermite: result.artifact,
        },
      };
    },
  };
}
