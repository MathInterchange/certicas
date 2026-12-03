// Positive real generators V²=alpha and W²=beta+gamma V.
// Rational square roots collapse to their rational values before comparison.
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { scalar } from "./local-limits.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  plus,
  times,
  format,
  one,
  zero,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
export function riccatiRadicals(
  alpha: Rational,
  beta: Rational,
  gamma: Rational,
) {
  const ring = new SparseRing(["V", "W"], "lex"),
    q = (c: Rational) => ring.constant(format(c));
  const sqrtV = rationalSquareRoot(alpha),
    V = sqrtV ? q(sqrtV) : ring.generator("V");
  const wSquared = q(beta).add(V.scale(gamma)),
    wRational = sqrtV ? plus(beta, times(gamma, sqrtV)) : undefined;
  const sqrtW = wRational && rationalSquareRoot(wRational),
    W = sqrtW ? q(sqrtW) : ring.generator("W");
  const vValue: Formula = sqrtV
    ? numberValue(sqrtV)
    : ["Sqrt", numberValue(alpha)];
  const wValue: Formula = sqrtW
    ? numberValue(sqrtW)
    : [
        "Sqrt",
        wRational
          ? numberValue(wRational)
          : [
              "Add",
              numberValue(beta),
              ["Multiply", numberValue(gamma), vValue],
            ],
      ];
  function mul(a: SparsePolynomial, b: SparsePolynomial) {
    const p = a.mul(b);
    // The inputs have degree at most one in either generator. Reducing W²
    // first may introduce one extra power of V.
    let sum = ring.constant(0);
    for (const [[i, j], c] of p.terms) {
      const term = V.pow(i).scale(c);
      sum = sum.add(term.mul(j === 2 ? wSquared : W.pow(j)));
    }
    return ring.fromTerms(
      sum.terms.map(([[i, j], c]) => [
        [i % 2, j],
        format(i >= 2 ? times(c, alpha) : c),
      ]),
    );
  }
  function read(f: Formula): SparsePolynomial | undefined {
    const c = scalar(f);
    if (c) return q(c);
    if (!Array.isArray(f)) return;
    const [op, a, b] = f;
    if (op === "Sqrt" && f.length === 2) {
      const arg = read(a);
      if (!arg) return;
      const t = arg.terms;
      if (arg.equals(wSquared)) return W;
      if (!t.length) return q(zero);
      if (t.length === 1 && t[0][0].every((e) => e === 0)) {
        const c = t[0][1],
          s = rationalSquareRoot(c);
        if (s) return q(s);
        for (const [square, root] of [
          [alpha, V],
          [wRational, W],
        ] as const) {
          if (!square) continue;
          const ratio = rationalSquareRoot(
            times(c, rational(square[1], square[0])),
          );
          if (ratio) return root.scale(ratio);
        }
      }
      return;
    }
    const l = read(a);
    if (!l) return;
    if (op === "Negate" && f.length === 2) return l.scale([-1n, 1n]);
    if (f.length !== 3) return;
    if (
      op === "Power" &&
      typeof b === "number" &&
      Number.isInteger(b) &&
      b > 0 &&
      b <= 16
    ) {
      let t = q(one);
      for (let j = 0; j < b; j++) t = mul(t, l);
      return t;
    }
    const r = read(b);
    if (!r) return;
    if (op === "Add") return l.add(r);
    if (op === "Subtract") return l.sub(r);
    if (op === "Multiply") return mul(l, r);
    if (
      op === "Divide" &&
      r.terms.length === 1 &&
      r.terms[0][0].every((e) => e === 0)
    ) {
      const [n, d] = r.terms[0][1];
      return l.scale(rational(d, n));
    }
  }
  return { V, W, vValue, wValue, q, read, mul };
}
