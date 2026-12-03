// Rationalize square roots Q(x)=S(x)^2(a+bx) on a principal sheet.
import {
  gcdPoly,
  multiply,
  quotientRemainder,
  zero,
  format,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { polynomial, numberValue, type Formula as F } from "./logarithmic.ts";
import {
  polynomialDerivative,
  polynomialAt,
  hermiteRational,
} from "./hermite-rational.ts";
import {
  T,
  constant,
  sum,
  product,
  negative,
  quotient,
  power,
  type Fraction,
} from "./rational-coordinate.ts";
import { realHalfPower } from "./quadratic-radical.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
export function rootSumPullback(input: F, parameters: readonly string[]) {
  if (parameters.length) return;
  function radicand(f: F): F | undefined {
    const half = realHalfPower(f);
    if (half) return half.Q;
    if (typeof f === "object")
      for (const a of f.slice(1)) {
        const q = radicand(a);
        if (q !== undefined) return q;
      }
  }
  const base = radicand(input);
  if (base === undefined) return;
  const Q = polynomial(base);
  if (!Q || Q.length < 4 || Q.length > 18) return;
  const S = gcdPoly(Q, polynomialDerivative(Q)),
    { quotient: L, remainder } = quotientRemainder(Q, multiply(S, S));
  if (L.length !== 2 || remainder.some(([n]) => n !== 0n) || S.length < 2)
    return;
  const scalar = (p: typeof Q): Fraction => [p, [[1n, 1n]]];
  const X = quotient(
    sum(power(T, 2), negative(scalar([L[0]]))),
    scalar([L[1]]),
  );
  const Y = product(
    T,
    S.reduceRight<Fraction>(
      (p, c) => sum(product(p, X), scalar([c])),
      constant(0n),
    ),
  );
  const t: F = ["Sqrt", polynomialAt(L, "x")],
    sheet: F = ["Multiply", polynomialAt(S, "x"), t];
  const guards: F[] = [
    ["Greater", ["Re", polynomialAt(L, "x")], 0],
    ["Greater", ["Re", sheet], 0],
  ];
  function pull(f: F): Fraction | undefined {
    if (f === "x") return X;
    if (typeof f === "number" && Number.isSafeInteger(f))
      return constant(BigInt(f));
    if (typeof f !== "object") return;
    const h = realHalfPower(f);
    if (h) {
      if (!same(base!, h.Q) || Math.abs(h.twice) > 12) return;
      if (h.twice < 0) guards.push(["NotEqual", h.Q, 0]);
      return power(Y, h.twice);
    }
    const a = pull(f[1]);
    if (!a) return;
    if (f[0] === "Negate" && f.length === 2) return negative(a);
    if (f.length !== 3) return;
    if (f[0] === "Power") {
      if (
        typeof f[2] !== "number" ||
        !Number.isSafeInteger(f[2]) ||
        Math.abs(f[2]) > 12 ||
        !f[2]
      )
        return;
      if (f[2] < 0) guards.push(["NotEqual", f[1], 0]);
      return power(a, f[2]);
    }
    const b = pull(f[2]);
    if (!b) return;
    if (f[0] === "Divide") {
      guards.push(["NotEqual", f[2], 0]);
      return quotient(a, b);
    }
    if (f[0] === "Multiply") return product(a, b);
    if (f[0] === "Add" || f[0] === "Subtract")
      return sum(a, f[0] === "Add" ? b : negative(b));
  }
  const R = pull(input);
  if (!R) return;
  const H = hermiteRational(
    ...product(R, quotient(product(constant(2n), T), scalar([L[1]]))),
  );
  if (!H) return;
  function compose(f: F): F {
    if (f === "x") return t;
    if (typeof f !== "object") return f;
    if (
      (f[0] === "ComplexLogSum" || f[0] === "AlgebraicLogSum") &&
      typeof f[2] === "object"
    ) {
      const root = "pole",
        w = f[2]
          .slice(1)
          .reduceRight<F>((p, c) => ["Add", ["Multiply", p, root], c], 0);
      const delta: F = ["Subtract", t, root],
        real = f[0] === "AlgebraicLogSum";
      const log: F = real
        ? ["Divide", ["Ln", ["Power", delta, 2]], 2]
        : ["Ln", delta];
      return ["RootSum", f[1], ["Function", ["Multiply", w, log], root]];
    }
    return [f[0], ...f.slice(1).map(compose)];
  }
  const value = compose(H.value);
  guards.push(["HolomorphicExpression", value, "x"]);
  const premises = guards.map((g, i) => ({
    id: "algebraic-sheet-" + i,
    expression: mathExpression(g),
  }));
  return {
    method:
      "integrate on a rational square-root sheet by algebraic logarithmic residues",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (!same(f, value))
        return {
          status: "unchecked",
          open: ["square_root_sheet_and_residues"],
          reason: "The submitted coordinate or residues differ.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Exact polynomial division proves Q=S²L. The positive-real-part sheet selects sqrt(Q)=S sqrt(L). In t=sqrt(L), the verified Hermite reduction integrates the rational differential with Jacobian 2t/L′. In each finite root sum the squarefree polynomial is independent of x, so differentiation acts on the summand. The residue identity W(r)P′(r)=N(r) at each simple pole reconstructs the rational remainder on each regular logarithmic component.",
        artifact: {
          square: S.map(format),
          linear: L.map(format),
          reduction: H.artifact,
        },
      };
    },
  };
}
