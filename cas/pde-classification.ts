import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const symbol = (s: unknown): s is string =>
  typeof s === "string" && /^[A-Za-z][A-Za-z0-9_]*$/.test(s) && s !== "Pi";
const sign = (p: SparsePolynomial) =>
  !p.terms.length
    ? 0
    : p.terms.length === 1 && p.terms[0][0].every((e) => e === 0)
      ? p.terms[0][1][0] > 0n
        ? 1
        : -1
      : undefined;
export function classifyPde(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["recipe", "command", "domains", "premises"].includes(k),
    ) ||
    (source.command !== undefined && source.command !== null) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const rec = source.recipe;
  if (!rec || typeof rec !== "object") return;
  const r = rec as Record<string, unknown>;
  if (
    r.kind !== "classify_pde" ||
    Object.keys(r).some(
      (k) => !["kind", "variables", "dependent", "equation"].includes(k),
    ) ||
    !Array.isArray(r.variables) ||
    r.variables.length !== 2
  )
    return;
  const [x, y] = r.variables,
    u = r.dependent,
    eq = translate(r.equation);
  if (
    ![x, y].every(symbol) ||
    !symbol(u) ||
    new Set([x, y, u]).size !== 3 ||
    !node(eq, "Equal", 2)
  )
    return;
  if (
    source.domains !== undefined &&
    (!source.domains ||
      typeof source.domains !== "object" ||
      Array.isArray(source.domains) ||
      Object.entries(source.domains).some(
        ([v, domain]) => ![x, y].includes(v) || domain !== "real",
      ))
  )
    return;
  const U: Formula = [u, x, y],
    d = (v: Formula, s: string): Formula => ["D", v, s],
    dx = d(U, x),
    dy = d(U, y);
  const jets = ["X", "Y", "U", "Ux", "Uy", "Uxx", "Uxy", "Uyy"];
  const R = new SparseRing(jets, "lex"),
    S = new SparseRing([x, y], "lex");
  const atoms = new Map<string, Formula>(
    [x, y, U, dx, dy, d(dx, x), d(dx, y), d(dy, y)].map((f, i) => [
      JSON.stringify(f),
      jets[i],
    ]),
  );
  atoms.set(JSON.stringify(d(dy, x)), "Uxy");
  const p = expand(R, renameAtoms(["Subtract", eq[1], eq[2]], atoms));
  if (!p) return;
  const coeffs = [S.constant(0), S.constant(0), S.constant(0)];
  for (const [v, c] of p.terms) {
    const axis = v.findIndex((e, i) => i >= 5 && e > 0);
    if (axis < 0) continue;
    if (v.slice(2).reduce((s, e) => s + e, 0) !== 1) return;
    coeffs[axis - 5] = coeffs[axis - 5].add(
      new SparsePolynomial(S, [[v.slice(0, 2), c]]),
    );
  }
  const [a, b, c] = coeffs;
  const discr = b.pow(2).sub(a.mul(c).scale([4n, 1n])),
    squaredNorm = a.pow(2).add(b.pow(2)).add(c.pow(2));
  const delta = polynomialFormula(discr),
    norm = polynomialFormula(squaredNorm);
  if (delta === undefined || norm === undefined) return;
  const fixedD = sign(discr),
    fixedN = sign(squaredNorm);
  const constantKind =
    fixedN === 0
      ? "BelowSecondOrder"
      : fixedD === 1
        ? "Hyperbolic"
        : fixedD === -1
          ? "Elliptic"
          : fixedD === 0 && fixedN === 1
            ? "Parabolic"
            : undefined;
  const value: Formula = constantKind ?? [
    "Which",
    ["Equal", norm, 0],
    "BelowSecondOrder",
    ["Greater", delta, 0],
    "Hyperbolic",
    ["Less", delta, 0],
    "Elliptic",
    "True",
    "Parabolic",
  ];
  function assess(f: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The candidate must classify the signature and the vanishing principal part at every real point.",
      open: ["principal_symbol_signature"],
    };
    // Sylvester's signature test uses the determinant of twice the real
    // symmetric coefficient matrix; the off-diagonal entries are B.
    const negativeDeterminant = b
      .mul(b)
      .sub(a.scale([2n, 1n]).mul(c.scale([2n, 1n])));
    function sameSign(g: Formula, h: SparsePolynomial) {
      const p = expand(S, g);
      if (!p) return false;
      if (!h.terms.length) return !p.terms.length;
      const lead = p.terms[0]?.[1];
      if (!lead) return false;
      const [m, n] = h.terms[0][1];
      const ratio = rational(lead[0] * n, lead[1] * m);
      return ratio[0] > 0n && p.equals(h.scale(ratio));
    }
    if (typeof f === "string") {
      if (f !== constantKind) return open;
    } else if (
      !node(f, "Which", 8) ||
      !node(f[1], "Equal", 2) ||
      f[1][2] !== 0 ||
      !sameSign(f[1][1], squaredNorm) ||
      f[2] !== "BelowSecondOrder" ||
      !node(f[3], "Greater", 2) ||
      f[3][2] !== 0 ||
      !sameSign(f[3][1], negativeDeterminant) ||
      f[4] !== "Hyperbolic" ||
      !node(f[5], "Less", 2) ||
      f[5][2] !== 0 ||
      !sameSign(f[5][1], negativeDeterminant) ||
      f[6] !== "Elliptic" ||
      f[7] !== "True" ||
      f[8] !== "Parabolic"
    )
      return open;
    return {
      status: "proven",
      reason:
        "Collecting the coefficients of both mixed derivatives gives the symmetric principal symbol on C² functions. Its determinant classifies a real binary quadratic form. A vanishing determinant gives rank one only when the principal part is nonzero; the squared norm isolates the lower-order locus.",
      artifact: {
        variables: [x, y],
        coefficients: coeffs.map((v) => v.toJSON()),
        negativeFourTimesDeterminant: negativeDeterminant.toJSON(),
        zeroSymbolTest: squaredNorm.toJSON(),
        assumedRegularity: "C2",
      },
    };
  }
  return { value, assess, domains: { [x]: "real", [y]: "real" } };
}
