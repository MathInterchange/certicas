// Hermite reduction over Q and the Rothstein–Trager residue resultant.
import {
  add,
  gcdPoly,
  inverseMod,
  multiply,
  quotientRemainder,
  one,
  zero,
  times,
  plus,
  rational,
  format,
  type Rational,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import {
  numberValue,
  splitRationalRoots,
  type Formula,
} from "./logarithmic.ts";
import { algebraicLogSum } from "./algebraic-log-sum.ts";
import { solveRationalColumns } from "./rational-elimination.ts";

const isZero = (p: Polynomial) => p.length === 1 && p[0][0] === 0n;
const scale = (p: Polynomial, r: Rational) =>
  r[0] === 0n ? [zero] : p.map((c) => times(c, r));
const deriv = (p: Polynomial) =>
  p.length === 1
    ? [zero]
    : p.slice(1).map((c, i) => times(c, [BigInt(i + 1), 1n]));
const sub = (a: Polynomial, b: Polynomial) => add(a, scale(b, [-1n, 1n]));
const rem = (a: Polynomial, b: Polynomial) => quotientRemainder(a, b).remainder;
const mon = (i: number): Polynomial => [...Array(i).fill(zero), one];
const unit = (q: Rational) => rational(q[1], q[0]);
function exact(a: Polynomial, b: Polynomial) {
  const { quotient, remainder } = quotientRemainder(a, b);
  if (!isZero(remainder))
    throw Error("Nonexact polynomial division in Hermite reduction");
  return quotient;
}
export function normalizeFraction(
  n: Polynomial,
  d: Polynomial,
): [Polynomial, Polynomial] {
  if (isZero(d)) throw RangeError("Zero field denominator");
  const g = gcdPoly(n, d),
    c = unit(d.at(-1)!);
  return [scale(exact(n, g), c), scale(exact(d, g), c)];
}
function polynomialAt(p: Polynomial, x: Formula): Formula {
  let out: Formula = numberValue(p.at(-1)!);
  for (let i = p.length - 2; i >= 0; i--) {
    out = out === 1 ? x : ["Multiply", out, x];
    if (p[i][0]) out = ["Add", out, numberValue(p[i])];
  }
  return out;
}
// Characteristic polynomial of multiplication by W in Q[t]/S. Its roots are
// exactly N(r)/S'(r) over the roots r of monic squarefree S.
function residueResultant(W: Polynomial, S: Polynomial) {
  const n = S.length - 1,
    coeff: Rational[] = [one],
    traces: Rational[] = [zero];
  let wk: Polynomial = [one];
  for (let k = 1; k <= n; k++) {
    wk = rem(multiply(wk, W), S);
    let col = wk,
      trace = zero;
    for (let j = 0; j < n; j++) {
      trace = plus(trace, col[j] ?? zero);
      col = rem(add([zero, ...col], [zero]), S);
    }
    traces.push(trace);
    let sum = zero;
    for (let i = 1; i <= k; i++)
      sum = plus(sum, times(traces[i], coeff[k - i]));
    coeff.push(times(sum, [-1n, BigInt(k)]));
  }
  return coeff.reverse();
}
export function hermiteRational(
  numerator: Polynomial,
  denominator: Polynomial,
  usePoleHints = true,
) {
  const [N, D] = normalizeFraction(numerator, denominator);
  if (D.length > 33) return;
  const { quotient: whole, remainder: N0 } = quotientRemainder(N, D);
  const P: Polynomial = isZero(whole)
    ? [zero]
    : [zero, ...whole.map((v, i) => times(v, [1n, BigInt(i + 1)]))];
  const V = gcdPoly(D, deriv(D)),
    S = exact(D, V),
    L = exact(multiply(S, deriv(V)), V);
  const columns: Polynomial[] = [];
  for (let i = 0; i < V.length - 1; i++) {
    const t = mon(i);
    columns.push(sub(multiply(S, deriv(t)), multiply(L, t)));
  }
  for (let i = 0; i < S.length - 1; i++) columns.push(multiply(V, mon(i)));
  const m = columns.length,
    rows = columns.map((_, j) => [
      ...columns.map((col) => col[j] ?? zero),
      N0[j] ?? zero,
    ]);
  const solved = m ? solveRationalColumns(rows, m)?.[0] : [];
  if (!solved) return;
  const trim = (v: Polynomial) => add(v.length ? v : [zero], [zero]);
  const X = trim(solved.slice(0, V.length - 1)),
    B = trim(solved.slice(V.length - 1));
  const rationalCheck = add(
    sub(multiply(S, deriv(X)), multiply(L, X)),
    multiply(B, V),
  );
  if (!isZero(sub(deriv(P), whole)) || !isZero(sub(rationalCheck, N0))) return;
  let F: Formula = polynomialAt(P, "x");
  const append = (a: Formula) => {
    F = F === 0 ? a : ["Add", F, a];
  };
  if (!isZero(X))
    append(["Divide", polynomialAt(X, "x"), polynomialAt(V, "x")]);
  const logarithms: { factor: string[]; residue: string }[] = [];
  let rt: Polynomial = [one],
    tail: unknown;
  if (!isZero(B)) {
    const W = rem(multiply(B, inverseMod(deriv(S), S)), S);
    if (!isZero(rem(sub(multiply(W, deriv(S)), B), S))) return;
    rt = residueResultant(W, S);
    let d = S,
      b = B;
    // An accessible rational pole also gives a residue when coefficient
    // growth puts the resultant outside the bounded rational-root search.
    const residues = splitRationalRoots(rt).roots;
    for (const root of usePoleHints ? splitRationalRoots(S).roots : []) {
      const residue = W.reduceRight((v, c) => plus(times(v, root), c), zero);
      if (!residues.some((q) => format(q) === format(residue)))
        residues.push(residue);
    }
    for (const residue of residues) {
      const g = gcdPoly(d, sub(W, [residue]));
      if (g.length === 1) continue;
      const left = exact(d, g);
      b = exact(sub(b, scale(multiply(left, deriv(g)), residue)), g);
      d = left;
      logarithms.push({ factor: g.map(format), residue: format(residue) });
      if (residue[0])
        append([
          "Multiply",
          numberValue(times(residue, [1n, 2n])),
          ["Ln", ["Power", polynomialAt(g, "x"), 2]],
        ]);
    }
    if (!isZero(b)) {
      if (d.length === 3) {
        // b/d = u d'/d + v/d. Complete the square in the monic d.
        const u = times(b[1] ?? zero, [1n, 2n]),
          v = plus(b[0], times(times(u, d[1]), [-1n, 1n]));
        const delta = plus(times(d[1], d[1]), times(d[0], [-4n, 1n]));
        if (!delta[0]) return;
        const y: Formula = ["Add", ["Multiply", 2, "x"], numberValue(d[1])];
        if (u[0])
          append([
            "Multiply",
            numberValue(times(u, [1n, 2n])),
            ["Ln", ["Power", polynomialAt(d, "x"), 2]],
          ]);
        const mag = delta[0] > 0n ? delta : times(delta, [-1n, 1n]),
          root: Formula = ["Sqrt", numberValue(mag)];
        const j: Formula =
          delta[0] < 0n
            ? ["Divide", ["Multiply", 2, ["Arctan", ["Divide", y, root]]], root]
            : [
                "Divide",
                [
                  "Ln",
                  [
                    "Power",
                    ["Divide", ["Subtract", y, root], ["Add", y, root]],
                    2,
                  ],
                ],
                ["Multiply", 2, root],
              ];
        if (v[0]) append(["Multiply", numberValue(v), j]);
        tail = {
          quadratic: d.map(format),
          discriminant: format(delta),
          logDerivative: format(u),
          constantRemainder: format(v),
        };
      } else {
        const residual: Formula = [
            "Divide",
            polynomialAt(b, "x"),
            polynomialAt(d, "x"),
          ],
          logs = algebraicLogSum(residual);
        if (!logs) return;
        const value = logs.value(),
          proof = logs.assess(value);
        if (proof.status !== "proven") return;
        tail = proof.artifact;
        append(value);
      }
    }
  }
  return {
    value: F,
    artifact: {
      numerator: N.map(format),
      denominator: D.map(format),
      polynomialPart: P.map(format),
      hermiteNumerator: X.map(format),
      repeatedPart: V.map(format),
      simpleNumerator: B.map(format),
      squarefreePart: S.map(format),
      residueResultant: rt.map(format),
      logarithms,
      ...(tail ? { algebraicResidues: tail } : {}),
    },
  };
}

export {
  polynomialAt,
  exact as exactQuotient,
  deriv as polynomialDerivative,
  scale as scalePolynomial,
  sub as subtractPolynomial,
};
