import { SparseRing } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import {
  proposeGroebner,
  verifyGroebner,
  parseIdealPolynomial,
  printPolynomial,
  type Ideal,
} from "./groebner.ts";
import {
  rationalDenominator,
  numberValue,
  type Formula,
} from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  format,
  plus,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { translate } from "./normalize-mathjson.mjs";
import type { Verdict } from "./trace.ts";
const open = (name: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted form has an unresolved exact polynomial identity or factor condition.",
  open: [name],
});
const name = (v: unknown): v is string =>
  typeof v === "string" && /^[a-z][a-z0-9_]*$/.test(v);

export function basisRequest(source: Record<string, unknown>) {
  const cmd = translate(source.command);
  if (
    Object.keys(source).some((k) => k !== "command") ||
    !Array.isArray(cmd) ||
    cmd[0] !== "GroebnerBasis" ||
    cmd.length !== 3
  )
    return;
  const [inputs, vars] = cmd.slice(1);
  if (
    !Array.isArray(vars) ||
    vars[0] !== "List" ||
    !vars.slice(1).every(name) ||
    !Array.isArray(inputs) ||
    inputs[0] !== "List" ||
    vars.length < 2 ||
    vars.length > 9 ||
    new Set(vars.slice(1)).size !== vars.length - 1
  )
    return;
  const variables = vars.slice(1),
    ring = new SparseRing(variables, "grevlex");
  const generators = inputs.slice(1).map((f) => expand(ring, f));
  if (generators.some((p) => !p)) return;
  const ideal: Ideal = {
    order: "grevlex",
    characteristic: 0,
    variables,
    polynomials: generators.map((p) => printPolynomial(p!)),
  };
  let witness: ReturnType<typeof proposeGroebner>;
  try {
    witness = proposeGroebner(ideal);
  } catch (error) {
    if (error instanceof RangeError) return;
    throw error;
  }
  const polynomials = witness.basis.map((s) =>
    polynomialFormula(parseIdealPolynomial(ideal, s)),
  );
  if (polynomials.some((f) => f === undefined)) return;
  function assess(candidate: Formula): Verdict {
    if (typeof candidate !== "object" || candidate[0] !== "List")
      return open("reduced_groebner_basis");
    const polys = candidate.slice(1).map((f) => expand(ring, f));
    if (polys.some((p) => !p)) return open("rational_polynomial_basis");
    return verifyGroebner(ideal, {
      basis: polys.map((p) => printPolynomial(p!)),
      pairs: witness.pairs,
    });
  }
  return {
    value: ["List", ...polynomials],
    assess,
    domains: Object.fromEntries(variables.map((v) => [v, "complex"])),
  };
}
export function simplePartialFractions(source: Record<string, unknown>) {
  const cmd = translate(source.command);
  if (
    Object.keys(source).some((k) => k !== "command") ||
    !Array.isArray(cmd) ||
    cmd[0] !== "PartialFraction" ||
    cmd.length !== 3 ||
    cmd[2] !== "x"
  )
    return;
  const f = rationalDenominator(cmd[1]);
  if (
    !f ||
    f.rest.length !== 1 ||
    f.roots.length !== f.d.length - 1 ||
    f.p.length >= f.d.length
  )
    return;
  const ring = new SparseRing(["x"], "lex"),
    from = (a: Rational[]) => ring.fromTerms(a.map((q, i) => [[i], format(q)]));
  const denominator = from(f.d),
    numerator = from(f.p);
  function at(p: Rational[], x: Rational) {
    return p.reduceRight((s, c) => plus(times(s, x), c), zero);
  }
  const derivative = f.d.slice(1).map((q, i) => times(q, [BigInt(i + 1), 1n]));
  const terms: Formula[] = [];
  for (const z of f.roots) {
    const [n, d] = at(derivative, z),
      residue = times(at(f.p, z), rational(d, n));
    if (residue[0])
      terms.push([
        "Divide",
        numberValue(residue),
        ["Subtract", "x", numberValue(z)],
      ]);
  }
  const value = terms.reduce<Formula>(
    (s, t) => (s === 0 ? t : ["Add", s, t]),
    0,
  );
  function assess(submitted: Formula): Verdict {
    const rows: Formula[] = [];
    function collect(t: Formula) {
      if (typeof t === "object" && t[0] === "Add" && t.length === 3) {
        collect(t[1]);
        collect(t[2]);
      } else rows.push(t);
    }
    collect(submitted);
    let sum = ring.constant(0);
    const seen = new Set<string>();
    for (const t of rows) {
      if (t === 0 && rows.length === 1) break;
      if (typeof t !== "object" || t[0] !== "Divide" || t.length !== 3)
        return open("simple_partial_fraction_form");
      const c = scalar(t[1]),
        q = expand(ring, t[2]);
      if (!c?.[0] || !q || q.terms[0]?.[0][0] !== 1)
        return open("simple_partial_fraction_form");
      const other = denominator.quotient(q);
      if (!other) return open("original_poles");
      const leading = q.terms[0][1],
        key = JSON.stringify(
          q.scale(rational(leading[1], leading[0])).toJSON(),
        );
      if (seen.has(key)) return open("distinct_partial_fractions");
      seen.add(key);
      sum = sum.add(other.scale(c));
    }
    if (!sum.equals(numerator)) return open("cleared_numerator_identity");
    return {
      status: "proven",
      reason:
        "Each submitted summand has a different simple pole of the original denominator. Multiplication by that denominator recovers the original numerator coefficient by coefficient.",
      artifact: {
        excludedPoles: f!.roots.map(format),
        clearedNumerator: sum.toJSON(),
      },
    };
  }
  return { value, assess, domains: { x: "complex" } };
}
export function conjugateLinearFactors(source: Record<string, unknown>) {
  const cmd = translate(source.command);
  if (
    Object.keys(source).some(
      (k) => !["command", "coefficientField"].includes(k),
    ) ||
    source.coefficientField !== "ComplexNumbers" ||
    !Array.isArray(cmd) ||
    cmd[0] !== "Factor" ||
    cmd.length !== 4 ||
    !name(cmd[2]) ||
    cmd[3] !== "ImaginaryUnit"
  )
    return;
  const x = cmd[2],
    ring = new SparseRing([x, "ImaginarySlot"], "lex"),
    f = expand(new SparseRing([x], "lex"), cmd[1]);
  if (!f || f.terms[0]?.[0][0] !== 2) return;
  const coeff = (j: number) => f.terms.find(([[k]]) => k === j)?.[1] ?? zero;
  const a = coeff(2),
    b = coeff(1),
    c = coeff(0);
  const twoA = rational(a[1], 2n * a[0]);
  const real = times(b, twoA),
    norm = plus(times([4n, 1n], times(a, c)), times([-1n, 1n], times(b, b)));
  if (norm[0] <= 0n) return;
  const root = rationalSquareRoot(norm);
  if (!root) return;
  const imag = times(root, twoA),
    shift: Formula = real[0] ? ["Add", x, numberValue(real)] : x;
  const offset: Formula =
    format(imag) === "1"
      ? "ImaginaryUnit"
      : ["Multiply", numberValue(imag), "ImaginaryUnit"];
  const first: Formula = ["Subtract", shift, offset],
    second: Formula = ["Add", shift, offset];
  const value: Formula = [
    "Multiply",
    format(a) === "1" ? first : ["Multiply", numberValue(a), first],
    second,
  ];
  const atoms = new Map<string, Formula>([
    [JSON.stringify(x), x],
    [JSON.stringify("ImaginaryUnit"), "ImaginarySlot"],
  ]);
  const modulus = ring.generator("ImaginarySlot").pow(2).add(ring.constant(1));
  function assess(raw: Formula): Verdict {
    if (typeof raw !== "object" || raw[0] !== "Multiply" || raw.length !== 3)
      return open("two_linear_factors");
    const factors = raw
      .slice(1)
      .map((q) => expand(ring, renameAtoms(q, atoms)));
    if (factors.some((p) => !p || p.terms[0]?.[0][0] !== 1))
      return open("two_linear_factors");
    const residual = factors[0]!.mul(factors[1]!).sub(expand(ring, cmd[1])!);
    const q = residual.quotient(modulus);
    if (!q) return open("product_in_complex_coefficient_field");
    return {
      status: "proven",
      reason:
        "The two submitted linear factors multiply to the original quadratic modulo i²+1. Their product has degree two, and each factor is irreducible over the complex numbers.",
      artifact: { coefficientField: "C", productIdentityQuotient: q.toJSON() },
    };
  }
  return { value, assess, domains: { [x]: "complex" } };
}
