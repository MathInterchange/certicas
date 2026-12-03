import { SparseRing, SparsePolynomial, nonzeroPoint } from "./sparse.ts";
import {
  expand,
  differentiateAxis,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { numberValue, type Formula } from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  format,
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

export function polynomialWave(
  x: string,
  t: string,
  tInitial: unknown,
  data: unknown,
  speedSquared: Rational,
) {
  const c = rationalSquareRoot(speedSquared),
    t0 = scalar(translate(tInitial));
  if (
    !c?.[0] ||
    !t0 ||
    !data ||
    typeof data !== "object" ||
    Object.keys(data).length !== 2 ||
    !("displacement" in data) ||
    !("velocity" in data)
  )
    return;
  const line = new SparseRing([x], "lex"),
    plane = new SparseRing([x, t], "lex");
  const f = expand(line, translate(data.displacement)),
    g = expand(line, translate(data.velocity));
  if (!f || !g) return;
  const F = polynomialFormula(f),
    G = polynomialFormula(g, true);
  if (F === undefined || G === undefined) return;
  const displacement: Formula = [
      "Multiply",
      numberValue(c),
      ["Subtract", t, numberValue(t0)],
    ],
    lo: Formula = ["Subtract", x, displacement],
    hi: Formula = ["Add", x, displacement];
  function substitute(p: Formula, w: Formula): Formula {
    return p === x
      ? w
      : typeof p === "object"
        ? [p[0], ...p.slice(1).map((a) => substitute(a, w))]
        : p;
  }
  const value: Formula = [
    "Add",
    ["Divide", ["Add", substitute(F, lo), substitute(F, hi)], 2],
    [
      "Divide",
      ["Subtract", substitute(G, hi), substitute(G, lo)],
      numberValue(times([2n, 1n], c)),
    ],
  ];
  const atInitial = (p: SparsePolynomial) =>
    new SparsePolynomial(
      line,
      p.terms.map(([[a, b], k]) => [
        [a],
        times(k, rational(t0[0] ** BigInt(b), t0[1] ** BigInt(b))),
      ]),
    );
  function residuals(v: unknown) {
    const U = expand(plane, translate(v));
    if (!U) return;
    const dt = differentiateAxis(U, 1),
      dxx = differentiateAxis(differentiateAxis(U, 0), 0);
    return [
      differentiateAxis(dt, 1).sub(dxx.scale(speedSquared)),
      atInitial(U).sub(f!),
      atInitial(dt).sub(g!),
    ];
  }
  function assess(v: unknown): Verdict {
    const rows = residuals(v);
    if (!rows)
      return {
        status: "unchecked",
        reason:
          "The candidate is outside the exact polynomial residual checker.",
        open: ["wave_residual_and_data"],
      };
    const names = ["wave equation", "initial displacement", "initial velocity"];
    const artifact = {
      speed: format(c!),
      initialTime: format(t0!),
      domain: "R²",
      regularity: "polynomial",
      residuals: rows.map((p) => p.toJSON()),
      characteristics: [lo, hi],
    };
    for (const [i, p] of rows.entries())
      if (p.terms.length) {
        const point = nonzeroPoint(p);
        if (i)
          point[t] = { numerator: String(t0![0]), denominator: String(t0![1]) };
        return {
          status: "refuted",
          reason:
            "The " +
            names[i] +
            " has a nonzero polynomial residual at the supplied point.",
          point,
          artifact,
        };
      }
    return {
      status: "proven",
      reason:
        "The wave residual and both initial traces vanish identically on the whole line. The two characteristic coordinates are invertible at nonzero wave speed, and the zero-data difference vanishes by d’Alembert’s formula. The submitted polynomial is the unique classical solution on the plane.",
      artifact,
    };
  }
  return {
    value,
    assess,
    post: (v: unknown) => residuals(v)?.map((p) => polynomialFormula(p)),
  };
}
