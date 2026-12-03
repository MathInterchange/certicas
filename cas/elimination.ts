import { SparseRing, SparsePolynomial, nonzeroPoint } from "./sparse.ts";
import {
  expand,
  coefficientX,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import { latex, mathExpression, realContext } from "./mathjson.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";

type Matrix = SparsePolynomial[][];
export type InvariantProblem = { parameters: string[] } & (
  | { kind: "Determinant"; matrix: Formula[][] }
  | { kind: "Resultant"; variable: string; left: Formula; right: Formula }
  | { kind: "Discriminant"; variable: string; polynomial: Formula }
);
// All elimination divisions are exact in the coefficient ring.
export function bareiss(matrix: Matrix, ring: SparseRing) {
  const a = matrix.map((row) => row.slice());
  let sign = 1n,
    previous = ring.constant(1);
  for (let k = 0; k < a.length - 1; k++) {
    const pivot = a.findIndex((row, i) => i >= k && row[k].terms.length !== 0);
    if (pivot < 0) return ring.constant(0);
    if (pivot !== k) {
      [a[k], a[pivot]] = [a[pivot], a[k]];
      sign = -sign;
    }
    for (let i = k + 1; i < a.length; i++) {
      for (let j = k + 1; j < a.length; j++) {
        const n = a[k][k].mul(a[i][j]).sub(a[i][k].mul(a[k][j]));
        const q = n.quotient(previous);
        if (!q) throw Error("Inexact fraction-free elimination");
        a[i][j] = q;
      }
    }
    previous = a[k][k];
  }
  return a[a.length - 1][a.length - 1].scale([sign, 1n]);
}
// Independent checker: signed cofactor expansion with no pivot or divisions.
function minors(a: Matrix): SparsePolynomial {
  if (a.length === 1) return a[0][0];
  let sum = a[0][0].ring.constant(0);
  for (const [j, entry] of a[0].entries()) {
    if (!entry.terms.length) continue;
    const term = entry.mul(
      minors(a.slice(1).map((row) => row.filter((_, k) => k !== j))),
    );
    sum = j % 2 === 0 ? sum.add(term) : sum.sub(term);
  }
  return sum;
}
function declaredPolynomial(ring: SparseRing, names: string[], f: Formula) {
  if (!names.length && JSON.stringify(f).includes('"unusedSlot"')) return;
  return expand(ring, f);
}
function prepare(p: InvariantProblem) {
  const names =
    p.kind === "Determinant" ? p.parameters : [p.variable, ...p.parameters];
  // A private generator represents Q when no free indeterminates are declared.
  const ring = new SparseRing(names.length ? names : ["unusedSlot"], "lex");
  function read(f: Formula) {
    const value = declaredPolynomial(ring, names, f);
    if (!value)
      throw RangeError("Expected a polynomial in the declared indeterminates");
    return value;
  }
  if (p.kind === "Determinant") {
    const n = p.matrix.length;
    if (n < 1 || n > 6 || p.matrix.some((row) => row.length !== n))
      throw RangeError("Expected a square matrix of order 1 through 6");
    return {
      ring,
      names,
      matrix: p.matrix.map((row) => row.map(read)),
      divisor: ring.constant(1),
      sign: 1n,
      command: [p.kind, ["List", ...p.matrix.map((row) => ["List", ...row])]],
      display:
        "\\det\\begin{pmatrix}" +
        p.matrix.map((row) => row.map(latex).join("&")).join("\\\\") +
        "\\end{pmatrix}",
    };
  }
  const left = read(p.kind === "Resultant" ? p.left : p.polynomial);
  const right = p.kind === "Resultant" ? read(p.right) : differentiateX(left);
  const degree = (f: SparsePolynomial) =>
    Math.max(-1, ...f.terms.map(([e]) => e[0]));
  const m = degree(left),
    n = degree(right);
  if (m < 0 || n < 0 || m + n < 1 || m + n > 6)
    throw RangeError(
      "Expected nonzero polynomials with total Sylvester order 1 through 6",
    );
  // Descending coefficients: n shifted rows of f followed by m shifted rows of g.
  function shifted(f: SparsePolynomial, d: number, count: number) {
    const coefficients = Array.from({ length: d + 1 }, (_, i) =>
      coefficientX(f, d - i),
    );
    return Array.from({ length: count }, (_, i) =>
      Array.from(
        { length: m + n },
        (_, j) => coefficients[j - i] ?? ring.constant(0),
      ),
    );
  }
  const disc = p.kind === "Discriminant";
  const command =
    p.kind === "Resultant"
      ? [p.kind, p.left, p.right, p.variable]
      : [p.kind, p.polynomial, p.variable];
  return {
    ring,
    names,
    matrix: [...shifted(left, m, n), ...shifted(right, n, m)],
    divisor: disc ? coefficientX(left, m) : ring.constant(1),
    sign: disc && ((m * (m - 1)) / 2) % 2 ? -1n : 1n,
    command,
    display:
      "\\operatorname{" +
      p.kind.toLowerCase() +
      "}_{" +
      p.variable +
      "}\\left(" +
      (p.kind === "Resultant" ? [p.left, p.right] : [p.polynomial])
        .map(latex)
        .join(",") +
      "\\right)",
  };
}
// Two determinant algorithms for a resultant node. Each recursive caller
// chooses one throughout the expression, including nested eliminations.
export function resultantFormula(
  p: Extract<InvariantProblem, { kind: "Resultant" }>,
  cofactor: boolean,
) {
  const { matrix, ring } = prepare(p);
  return polynomialFormula(cofactor ? minors(matrix) : bareiss(matrix, ring));
}
export function invariantCommand(p: InvariantProblem) {
  return prepare(p).command;
}
export async function checkInvariant(
  p: InvariantProblem,
  value: Formula,
  receipt: Receipt,
  raw: unknown = value,
) {
  const { ring, names, matrix, divisor, sign, command, display } = prepare(p);
  const v = declaredPolynomial(ring, names, value);
  let assessment: Verdict = {
    status: "unchecked",
    reason: "The candidate has an open polynomial identity.",
    open: ["polynomial_identity"],
  };
  if (v) {
    const expected = minors(matrix).scale([sign, 1n]);
    const residual = v.mul(divisor).sub(expected);
    if (!residual.terms.length)
      assessment = {
        status: "proven",
        reason:
          "Signed cofactor expansion verifies the polynomial identity coefficient by coefficient in the declared ring.",
        artifact: {
          order: matrix.length,
          cofactorValue: expected.toJSON(),
          clearingFactor: divisor.toJSON(),
        },
      };
    else {
      // A nonzero cleared residual refutes a quotient identity only where its divisor is nonzero.
      const witness = divisor.terms.some(([e]) => e.some((i) => i))
        ? nonzeroPoint(residual.mul(divisor))
        : nonzeroPoint(residual);
      if (!names.length) delete witness.unusedSlot;
      assessment = {
        status: "refuted",
        reason:
          "The proposed polynomial disagrees with the cofactor identity at the exact assignment.",
        point: witness,
        artifact: { residual: residual.toJSON() },
      };
    }
  }
  const { variables, dictionaries } = realContext(names);
  return {
    value,
    trace: await makeTrace(
      {
        latex: display,
        source: { syntax: "MathJSON", text: JSON.stringify(command) },
      },
      mathExpression(value),
      raw,
      receipt,
      p.kind.toLowerCase(),
      "defined_and_equal",
      assessment,
      "check by independent signed minors",
      variables,
      dictionaries,
    ),
  };
}
export async function polynomialInvariant(p: InvariantProblem) {
  const { matrix, ring, sign, divisor, command } = prepare(p);
  const polynomial = bareiss(matrix, ring).scale([sign, 1n]).quotient(divisor);
  if (!polynomial) throw Error("Inexact discriminant identity");
  const value = polynomialFormula(polynomial);
  if (value === undefined)
    throw RangeError("Polynomial exceeds the expression budget");
  return checkInvariant(p, value, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    representation: "sparse rational polynomials",
    command: JSON.stringify(command),
  });
}
