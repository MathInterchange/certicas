import { realLifts } from "./real-root-isolation.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import { solveRationalColumns } from "./rational-elimination.ts";
import {
  add,
  multiply,
  quotientRemainder,
  zero,
  one,
  times,
  rational,
  format,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const ring = new SparseRing(["x"], "lex");
function dense(f: Formula) {
  const p = expand(ring, f);
  if (!p || (p.terms[0]?.[0][0] ?? 0) > 16) return;
  const result: Polynomial = Array(1 + (p.terms[0]?.[0][0] ?? 0)).fill(zero);
  for (const [[k], c] of p.terms) result[k] = c;
  return result;
}
const isZero = (p: Polynomial) => p.length === 1 && !p[0][0];
function list(p: Polynomial): Formula {
  return ["List", ...p.map(numberValue)];
}
function readList(f: Formula) {
  if (!Array.isArray(f) || f[0] !== "List" || f.length < 2 || f.length > 18)
    return;
  const p: Polynomial = [];
  for (const v of f.slice(1)) {
    const q = scalar(v);
    if (!q) return;
    p.push(q);
  }
  return add(p, [zero]);
}
export function algebraicLogSum(input: Formula) {
  if (!Array.isArray(input) || input.length !== 3 || input[0] !== "Divide")
    return;
  const denominator = input[2];
  const num = dense(input[1]),
    den = dense(input[2]);
  if (
    !num ||
    !den ||
    den.length < 3 ||
    den.length > 9 ||
    num.length >= den.length ||
    isZero(num)
  )
    return;
  const deg = den.length - 1,
    lc = den[deg],
    inv = rational(lc[1], lc[0]);
  const P = den.map((c) => times(c, inv)),
    N = num.map((c) => times(c, inv));
  const derivative = P.slice(1).map((c, k) => times(c, [BigInt(k + 1), 1n]));
  const remainder = (p: Polynomial) => quotientRemainder(p, P).remainder;
  // Multiplication by P' on Q[t]/P. Solve for a Bezout witness and the
  // residues together. A singular matrix means that P has a repeated root.
  const columns = Array.from({ length: deg }, (_, k) =>
    remainder([...Array(k).fill(zero), ...derivative]),
  );
  const rows = columns.map((_, i) => [
    ...columns.map((col) => col[i] ?? zero),
    i === 0 ? one : zero,
    N[i] ?? zero,
  ]);
  const solution = solveRationalColumns(rows, deg);
  if (!solution) return;
  const [inverse, weights] = solution;
  const noRealRoots =
    deg % 2 === 0 && realLifts(P.map(format), []).check([], []);
  const value: Formula = [
    noRealRoots ? "ComplexLogSum" : "AlgebraicLogSum",
    list(P),
    list(add(weights, [zero])),
    "x",
  ];
  function assess(candidate: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted root set and logarithmic residues must give the original rational function.",
      open: ["simple_poles_and_residues"],
    };
    let f = candidate;
    if (Array.isArray(f) && f[0] === "Add" && f.length === 3) {
      if (scalar(f[1])) f = f[2];
      else if (scalar(f[2])) f = f[1];
    }
    if (
      !Array.isArray(f) ||
      f.length !== 4 ||
      (f[0] !== "AlgebraicLogSum" &&
        !(noRealRoots && f[0] === "ComplexLogSum")) ||
      f[3] !== "x"
    )
      return open;
    const roots = readList(f[1]),
      w = readList(f[2]);
    if (!roots || !w || roots.length !== P.length) return open;
    const sameRoots = roots.every(
      (q, i) => format(q) === format(times(P[i], roots[deg])),
    );
    const residueError = remainder(
      add(
        multiply(w, derivative),
        N.map(([n, d]) => [-n, d]),
      ),
    );
    const bezoutError = remainder(
      add(multiply(inverse, derivative), [[-1n, 1n]]),
    );
    if (!sameRoots || !isZero(bezoutError) || !isZero(residueError))
      return open;
    return {
      status: "proven",
      reason:
        f[0] === "ComplexLogSum"
          ? "The Bezout and residue identities establish the simple-pole decomposition. Sturm counts no real roots. The principal logarithms are analytic off their translated negative real rays; on the real axis conjugate roots give conjugate terms, so their sum is real and has derivative N/P everywhere."
          : "The Bezout identity makes every pole simple. At each root r the submitted weight W(r) satisfies W(r)P′(r)=N(r). The partial-fraction sum therefore has the same residues as N/P and both vanish at infinity. For real x away from poles the derivative of each real logarithmic term is Re(W(r)/(x−r)), including along the negative real ray.",
      artifact: {
        ...(f[0] === "ComplexLogSum" && {
          sturmRealRoots: 0,
          logBranch: "principal, off each ray r+(-infinity,0]",
        }),
        denominator: P.map(format),
        bezoutInverse: inverse.map(format),
        residuePolynomial: w.map(format),
        domain: ["NotEqual", denominator, 0],
        constants: "one per connected component",
      },
    };
  }
  return {
    method: "integrate simple algebraic poles by their exact residues",
    value: () => value,
    assess,
    premises: [],
  };
}
