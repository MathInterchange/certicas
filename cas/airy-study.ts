// Real Airy equations y''=P(x)y on R, with P affine and nonconstant.
import { nthRoot } from "../prototypes/integer-factorization/math.ts";
import {
  format,
  plus,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { literal, type Formula } from "./logarithmic.ts";
import {
  expand,
  polynomialFormula,
  differentiateX,
} from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import type { Verdict } from "./trace.ts";
const is = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
function coefficient(f: SparsePolynomial, degree: readonly number[]): Rational {
  return f.terms.find(([e]) => e.every((n, i) => n === degree[i]))?.[1] ?? zero;
}
function affine(ring: SparseRing, f: Formula) {
  const p = expand(ring, f);
  return p && p.terms.every(([e]) => e.reduce((a, b) => a + b, 0) <= 1)
    ? p
    : undefined;
}
function exactCube([n, d]: Rational) {
  const abs = n < 0n ? -n : n;
  if (!abs) return;
  const top = nthRoot(abs, 3),
    bottom = nthRoot(d, 3);
  if (top ** 3n === abs && bottom ** 3n === d)
    return rational(n < 0n ? -top : top, bottom);
}
const timesExpr = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const addExpr = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const open = (id: string, reason: string, artifact?: unknown): Verdict => ({
  status: "unchecked",
  reason,
  open: [id],
  artifact,
});
type Mode = {
  head: "AiryAi" | "AiryBi";
  argument: SparsePolynomial;
  amplitude: SparsePolynomial;
  residual: SparsePolynomial;
};
export function airyStudy(source: unknown) {
  if (
    !source ||
    typeof source !== "object" ||
    !("command" in source) ||
    !is(source.command, "DSolve", 3)
  )
    return;
  const [, equations, y, x] = source.command;
  if (
    typeof x !== "string" ||
    typeof y !== "string" ||
    x === y ||
    ![x, y].every((v) => /^[a-z][A-Za-z0-9_]*$/.test(v)) ||
    !is(equations, "List", 1) ||
    !is(equations[1], "Equal", 2)
  )
    return;
  const equation = equations[1],
    yt = [y, x],
    d2 = ["D", ["D", yt, x], x];
  if (!same(equation[1], d2) || !is(equation[2], "Multiply", 2)) return;
  if (
    !Object.keys(source).every((k) =>
      ["command", "equation", "initial", "domains", "premises"].includes(k),
    ) ||
    ("domains" in source &&
      !same(source.domains, {}) &&
      !same(source.domains, { [x]: "real" })) ||
    ("premises" in source && !same(source.premises, [])) ||
    ("initial" in source && !same(source.initial, [])) ||
    ("equation" in source && !same(source.equation, equation))
  )
    return;
  const [, l, r] = equation[2],
    rhs = same(l, yt) ? r : same(r, yt) ? l : undefined;
  const X = new SparseRing([x], "lex"),
    K = new SparseRing(["C1", "C2"], "lex");
  const rhsPoly = rhs === undefined ? undefined : affine(X, rhs);
  if (!rhsPoly) return;
  const slope = exactCube(coefficient(rhsPoly, [1]));
  if (!slope) return;
  const b = coefficient(rhsPoly, [0]),
    shift = times(b, rational(slope[1] ** 2n, slope[0] ** 2n));
  const phase = polynomialFormula(
    X.fromTerms([
      [[1], format(slope)],
      [[0], format(shift)],
    ]),
  );
  if (phase === undefined) return;
  const value: Formula = [
    "Add",
    ["Multiply", "C1", ["AiryAi", phase]],
    ["Multiply", "C2", ["AiryBi", phase]],
  ];
  function analyze(v: unknown) {
    const modes = new Map<string, Mode>();
    function read(term: Formula, multiplier: SparsePolynomial): boolean {
      if (term === 0) return true;
      if (is(term, "Add", 2) || is(term, "Subtract", 2))
        return (
          read(term[1], multiplier) &&
          read(
            term[2],
            term[0] === "Add" ? multiplier : multiplier.scale([-1n, 1n]),
          )
        );
      if (is(term, "Negate", 1))
        return read(term[1], multiplier.scale([-1n, 1n]));
      if (is(term, "Multiply", 2)) {
        for (const [s, m] of [
          [term[1], term[2]],
          [term[2], term[1]],
        ]) {
          const c = affine(K, s);
          if (!c) continue;
          const product = multiplier.mul(c);
          if (product.terms.some(([e]) => e[0] + e[1] > 1)) return false;
          return read(m, product);
        }
        return false;
      }
      if (!is(term, "AiryAi", 1) && !is(term, "AiryBi", 1)) return false;
      const argument = affine(X, term[1]);
      if (!argument) return false;
      const head = term[0] as Mode["head"],
        key = head + JSON.stringify(argument.toJSON().terms);
      const prev = modes.get(key);
      if (prev) {
        prev.amplitude = prev.amplitude.add(multiplier);
        return true;
      }
      // For an affine g, D²[A(g)] = g'² g A(g) for A = Ai or Bi.
      const derivative = differentiateX(argument);
      const residual = argument.mul(derivative).mul(derivative).sub(rhsPoly!);
      modes.set(key, { head, argument, amplitude: multiplier, residual });
      return true;
    }
    if (!read(v as Formula, K.constant(1))) return;
    return [...modes.values()].filter((m) => m.amplitude.terms.length > 0);
  }
  function assess(v: unknown): Verdict {
    const modes = analyze(v);
    if (!modes)
      return open(
        "airy_family",
        "The submitted formula is outside the affine Airy family checker.",
      );
    const residual = modes.every((m) => !m.residual.terms.length);
    const row = (head: Mode["head"]) =>
      modes
        .filter((m) => m.head === head)
        .reduce((p, m) => p.add(m.amplitude), K.constant(0));
    const a = row("AiryAi"),
      b = row("AiryBi"),
      ad = times(coefficient(a, [1, 0]), coefficient(b, [0, 1])),
      bc = times(coefficient(a, [0, 1]), coefficient(b, [1, 0]));
    const determinant = plus(ad, [-bc[0], bc[1]]);
    const artifact = {
      domain: "real line",
      parameters: { C1: "real", C2: "real" },
      dimension: 2,
      residualMultipliers: modes.map((m) => ({
        head: m.head,
        phase: m.argument.toJSON().terms,
        residual: m.residual.toJSON().terms,
      })),
      obligations: {
        regularity: "proven",
        residual: residual ? "proven" : "unchecked",
        generality: residual && determinant[0] ? "proven" : "unchecked",
        initial: "not specified",
      },
      ...(residual
        ? {
            airyBasisWronskian: ["Divide", literal(slope!), "Pi"],
            coefficientDeterminant: format(determinant),
          }
        : {}),
      identities: [
        "https://dlmf.nist.gov/9.2.E1",
        "https://dlmf.nist.gov/9.2.E7",
      ],
    };
    if (!residual)
      return open(
        "differential_residual",
        "The submitted Airy terms have a nonzero differential residual multiplier.",
        artifact,
      );
    if (!determinant[0])
      return open(
        "all_real_solution_branches",
        "The submitted solutions satisfy the ODE, but the two independent Airy coefficients are not both free.",
        artifact,
      );
    return {
      status: "proven",
      reason:
        "The exact second-derivative residual vanishes. The Airy basis on the real line has Wronskian equal to the nonzero phase slope divided by π. The invertible affine map of its two real coefficients spans all solutions.",
      artifact,
    };
  }
  function post(v: unknown): Formula[] | undefined {
    const modes = analyze(v);
    if (!modes) return;
    let sum: Formula = 0;
    for (const m of modes) {
      // The pinned ODE workload sets arbitrary constants to one for sampling.
      if (!m.residual.terms.length) continue;
      const c = literal(
          m.amplitude.terms.reduce((s, [, a]) => plus(s, a), zero),
        ),
        p = polynomialFormula(m.residual),
        z = polynomialFormula(m.argument);
      if (c === undefined || p === undefined || z === undefined) return;
      sum = addExpr(sum, timesExpr(timesExpr(c, p), [m.head, z]));
    }
    return [sum];
  }
  return { value, assess, post };
}
