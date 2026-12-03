import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand, differentiateX } from "./polynomial-primitive.ts";
import {
  coefficients,
  degree,
  rationalFraction,
  plusF as add,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

// Triangular holonomic system for a rational weight times a Gaussian and an error function.
export function gaussianErrorPrimitive(
  input: F,
  parameters: readonly string[],
) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    g = new Map<string, F>();
  let argument: F | undefined,
    head = "",
    phase: F = 0;
  const anchor: F = div(1, 8);
  function peel(f: F, sign: number): F {
    if (typeof f === "object") {
      if (f[0] === "Multiply")
        return f
          .slice(1)
          .map((z) => peel(z, sign))
          .reduce(mul, 1);
      if (f[0] === "Divide" && f.length === 3)
        return div(peel(f[1], sign), peel(f[2], -sign));
      if (
        sign === 1 &&
        f.length === 2 &&
        argument === undefined &&
        ["Erf", "Erfc", "Erfi"].includes(f[0])
      ) {
        argument = f[1];
        head = f[0];
        return 1;
      }
      if (f[0] === "Exp" && f.length === 2) {
        phase = add(phase, mul(sign, f[1]));
        return 1;
      }
    }
    return f;
  }
  const weight = peel(input, 1);
  if (argument === undefined) return;
  const affine = expand(ring, argument),
    P = expand(ring, phase),
    frac = rationalFraction(weight, ring, g);
  if (!affine || degree(affine) !== 1 || !P || degree(P) > 2 || !frac) return;
  const [N, D] = frac;
  if (!N.terms.length || !D.terms.length || degree(N) > 12 || degree(D) > 12)
    return;
  const e = coefficients(affine),
    pn = coefficients(N),
    pd = coefficients(D),
    pc = coefficients(P);
  if (!e || !pn || !pd || !pc) return;
  const evalAt = (c: F[]) =>
    c.reduceRight<F>((a, b) => add(b, mul(anchor, a)), 0);
  const sigma = head === "Erfi" ? 1 : -1,
    sign = head === "Erfc" ? -1 : 1;
  const start = evalAt(e),
    W = mul(div(evalAt(pn), evalAt(pd)), ["Exp", evalAt(pc)]),
    u = mul(W, [head, start]);
  const v = mul(
    W,
    mul(div(mul(2 * sign, e[1]), ["Sqrt", "Pi"]), [
      "Exp",
      mul(sigma, ["Power", start, 2]),
    ]),
  );
  const A = N.mul(D),
    num = differentiateX(N)
      .mul(D)
      .sub(differentiateX(D).mul(N))
      .add(A.mul(differentiateX(P)));
  const an = coefficients(num),
    ad = coefficients(A);
  if (!an || !ad) return;
  const B = e.map((c) => mul(mul(2 * sigma, e[1]), c));
  for (const c of [pn, pd])
    g.set(JSON.stringify(c), [
      "EulerPolynomialChart",
      ["List", ...c],
      anchor,
      "x",
    ]);
  const value: F = [
    "TriangularHolonomicPrimitive",
    ["List", ...an],
    ["List", ...ad],
    ["List", ...B],
    anchor,
    "x",
    u,
    v,
  ];
  const premises = [...g.values()].map((f, i) => ({
    id: "holonomic-domain-" + i,
    expression: mathExpression(f),
  }));
  return {
    method:
      "integrate a Gaussian error-function product through its holonomic system",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      return JSON.stringify(f) === JSON.stringify(value)
        ? {
            status: "proven",
            used: premises.map((v) => v.id),
            reason:
              "Put S=(N/D)exp(P), H the original error function, U=SH and V=SH′. Exact polynomial arithmetic gives A=S′/S and B=H″/H′ from the affine error-function argument (the identity V′=(A+B)V also holds at zero slope). The submitted initial data and system F′=U, U′=AU+V, V′=(A+B)V uniquely determine the anchored primitive on the regular chart.",
            artifact: {
              weightNumerator: pn,
              weightDenominator: pd,
              phase: pc,
              errorFunction: head,
              argument: e,
            },
          }
        : {
            status: "unchecked",
            open: ["holonomic_system_initial_values"],
            reason:
              "The submitted differential system or its initial conditions differ from the checked reduction.",
          };
    },
  };
}
