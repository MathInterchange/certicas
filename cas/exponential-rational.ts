// Exponential extension of Q(x), with a nonconstant affine exponent.
import {
  add,
  multiply,
  gcdPoly,
  zero,
  one,
  times,
  plus,
  rational,
  format,
  type Polynomial,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import {
  numberValue,
  polynomial,
  splitRationalRoots,
  type Formula,
} from "./logarithmic.ts";
import {
  normalizeFraction,
  polynomialAt,
  polynomialDerivative,
  exactQuotient,
  scalePolynomial,
  subtractPolynomial,
} from "./hermite-rational.ts";
import { solveRationalColumns } from "./rational-elimination.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const unit: Polynomial = [one];
const isZero = (p: Polynomial) => p.length === 1 && p[0][0] === 0n;
const node = (
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function at(p: Polynomial, x: Rational) {
  return p.reduceRight((s, c) => plus(times(s, x), c), zero);
}

export function exponentialRational(input: Formula) {
  let phase: Formula | undefined;
  const holes = new Map<string, Formula>();
  function coefficient(f: Formula): [Polynomial, Polynomial] | undefined {
    if (node(f, "Exp", 1) && phase === undefined) {
      phase = f[1];
      return [unit, unit];
    }
    const p = polynomial(f);
    if (p) return [p, unit];
    if (!node(f, "Divide", 2) && !node(f, "Multiply", 2)) return;
    const left = coefficient(f[1]),
      prior = phase,
      right = coefficient(f[2]);
    if (!left || !right) return;
    if (f[0] === "Multiply")
      return [multiply(left[0], right[0]), multiply(left[1], right[1])];
    if (phase !== prior || isZero(right[0])) return;
    if (right[0].length > 1) {
      const divisor = polynomialAt(right[0], "x");
      holes.set(JSON.stringify(divisor), divisor);
    }
    return [multiply(left[0], right[1]), multiply(left[1], right[0])];
  }
  const pair = coefficient(input);
  if (!pair || phase === undefined || pair[1].length === 1) return;
  const exponent = polynomial(phase);
  if (!exponent || exponent.length !== 2) return;
  const [offset, slope] = exponent;
  const [N, D] = normalizeFraction(...pair);
  if (N.length > 33 || D.length > 17) return;
  const V = gcdPoly(D, polynomialDerivative(D)),
    S = exactQuotient(D, V);
  const K = subtractPolynomial(
    scalePolynomial(S, slope),
    exactQuotient(multiply(S, polynomialDerivative(V)), V),
  );
  // Y=U/V. Solve S U' + K U + V B = N, deg(B)<deg(S).
  const sizeU = V.length - 1 + Math.max(0, N.length - D.length + 1),
    sizeB = S.length - 1;
  const size = sizeU + sizeB;
  const columns: Polynomial[] = [];
  for (let i = 0; i < size; i++) {
    const monomial = [
      ...Array<Rational>(i < sizeU ? i : i - sizeU).fill(zero),
      one,
    ];
    columns.push(
      i < sizeU
        ? add(
            multiply(S, polynomialDerivative(monomial)),
            multiply(K, monomial),
          )
        : multiply(V, monomial),
    );
  }
  const rows = columns.map((_, i) => [
    ...columns.map((col) => col[i] ?? zero),
    N[i] ?? zero,
  ]);
  const solution = size ? solveRationalColumns(rows, size)?.[0] : [];
  if (!solution) return;
  const U = add(solution.slice(0, sizeU), [zero]),
    B = add(solution.slice(sizeU), [zero]);
  if (
    !isZero(
      subtractPolynomial(
        add(
          add(multiply(S, polynomialDerivative(U)), multiply(K, U)),
          multiply(V, B),
        ),
        N,
      ),
    )
  )
    return;
  const summands: Formula[] = [];
  if (!isZero(U)) {
    const top = polynomialAt(U, "x"),
      bot = polynomialAt(V, "x");
    summands.push([
      "Multiply",
      ["Exp", phase],
      bot === 1 ? top : ["Divide", top, bot],
    ]);
  }
  const residues: { root: string; residue: string }[] = [];
  let reconstructed: Polynomial = [zero];
  if (!isZero(B)) {
    for (const root of splitRationalRoots(S).roots) {
      const num = at(B, root);
      if (!num[0]) continue;
      const den = at(polynomialDerivative(S), root);
      const residue = times(num, rational(den[1], den[0]));
      const shift = numberValue(root);
      const ei: Formula = [
        "ExpIntegralEi",
        ["Multiply", numberValue(slope), ["Subtract", "x", shift]],
      ];
      const factor = plus(offset, times(slope, root));
      const amplitude: Formula = factor[0]
        ? ["Multiply", numberValue(residue), ["Exp", numberValue(factor)]]
        : numberValue(residue);
      summands.push(amplitude === 1 ? ei : ["Multiply", amplitude, ei]);
      residues.push({ root: format(root), residue: format(residue) });
      reconstructed = add(
        reconstructed,
        scalePolynomial(exactQuotient(S, [[-root[0], root[1]], one]), residue),
      );
    }
    if (!isZero(subtractPolynomial(reconstructed, B))) return;
  }
  const value = summands.reduce<Formula>(
    (s, t) => (s === 0 ? t : ["Add", s, t]),
    0,
  );
  const premises = [...holes.values()].map((q, i) => ({
    id: "exponential-denominator-" + (i + 1),
    expression: mathExpression(["NotEqual", q, 0]),
  }));
  return {
    method:
      "solve the rational exponential differential equation by coefficient comparison",
    value: () => value,
    premises,
    assess(candidate: Formula): Verdict {
      if (JSON.stringify(candidate) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["exponential_rational_identity"],
          reason:
            "The submitted primitive differs from the checked rational and residue terms.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "The exact coefficient identity yields Y′+αY=R−B/S. Each submitted Ei term differentiates to its simple-pole contribution times the original exponential. A nonzero residual simple pole obstructs a rational solution: differentiation increases every rational pole order, whereas multiplication by α preserves it.",
        artifact: {
          numerator: N.map(format),
          denominator: D.map(format),
          slope: format(slope),
          U: U.map(format),
          V: V.map(format),
          B: B.map(format),
          S: S.map(format),
          residues,
        },
      };
    },
  };
}
