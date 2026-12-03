import { SparseRing, SparsePolynomial, nonzeroPoint } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  rational,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const degree = (p: SparsePolynomial) => p.terms[0]?.[0][0] ?? -1;
const coefficient = (p: SparsePolynomial, power: number) =>
  p.terms.find(([[d]]) => d === power)?.[1] ?? zero;

// In characteristic zero an affine change makes an inner factor monic with
// zero constant term. The leading coefficients of f determine it triangularly.
function decompose(f: SparsePolynomial, minimum: number) {
  const ring = f.ring,
    n = degree(f),
    [a, b] = coefficient(f, n);
  const x = ring.generator(ring.variables[0]);
  const normalized = f.scale(rational(b, a));
  for (let e = minimum; e * minimum <= n; e++) {
    if (n % e) continue;
    const k = n / e;
    let h = x.pow(e);
    for (let j = 1; j < e; j++) {
      const [num, den] = coefficient(normalized.sub(h.pow(k)), n - j);
      h = h.add(x.pow(e - j).scale(rational(num, den * BigInt(k))));
    }
    let rest = f,
      g = ring.constant(0);
    for (let i = k; i >= 0; i--) {
      const c = coefficient(rest, i * e);
      g = g.add(x.pow(i).scale(c));
      rest = rest.sub(h.pow(i).scale(c));
    }
    if (!rest.terms.length) return [g, h] as const;
  }
}
export function polynomialDecomposition(source: Record<string, unknown>) {
  if (
    source.command !== null ||
    Object.keys(source).some(
      (k) => !["command", "recipe", "unsupported"].includes(k),
    )
  )
    return;
  const recipe = source.recipe as Record<string, unknown> | undefined;
  if (
    !recipe ||
    recipe.kind !== "polynomial_decomposition" ||
    recipe.components !== 2 ||
    Object.keys(recipe).some(
      (k) =>
        ![
          "kind",
          "polynomial",
          "variable",
          "components",
          "minimumDegree",
        ].includes(k),
    )
  )
    return;
  const { variable, minimumDegree } = recipe;
  if (
    typeof variable !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(variable) ||
    typeof minimumDegree !== "number" ||
    !Number.isSafeInteger(minimumDegree) ||
    minimumDegree < 2
  )
    return;
  const ring = new SparseRing([variable], "lex");
  const f = expand(ring, translate(recipe.polynomial));
  if (!f || degree(f) < minimumDegree ** 2 || degree(f) > 48) return;
  const parts = decompose(f, minimumDegree);
  if (!parts) return;
  const g = polynomialFormula(parts[0]),
    h = polynomialFormula(parts[1]);
  if (g === undefined || h === undefined) return;
  const requiredDegree = minimumDegree,
    original = f;
  function assess(raw: Formula): Verdict {
    const unresolved: Verdict = {
      status: "unchecked",
      reason:
        "Two exact rational polynomials of the required degrees must compose to the input.",
      open: ["nontrivial_polynomial_composition"],
    };
    if (!Array.isArray(raw) || raw[0] !== "Tuple" || raw.length !== 3)
      return unresolved;
    const outer = expand(ring, translate(raw[1])),
      inner = expand(ring, translate(raw[2]));
    if (!outer || !inner) return unresolved;
    if (
      degree(outer) < requiredDegree ||
      degree(inner) < requiredDegree ||
      degree(outer) * degree(inner) > 128
    )
      return unresolved;
    let composed = ring.constant(0);
    for (let i = degree(outer); i >= 0; i--)
      composed = composed
        .mul(inner)
        .add(ring.constant(1).scale(coefficient(outer, i)));
    const residual = composed.sub(original);
    if (residual.terms.length)
      return {
        status: "refuted",
        reason:
          "Exact composition differs from the requested polynomial at the recorded point.",
        point: nonzeroPoint(residual),
        artifact: { residual: residual.toJSON() },
      };
    return {
      status: "proven",
      reason:
        "Horner substitution of the submitted inner polynomial into the outer polynomial recovers every input coefficient. Both component degrees satisfy the request.",
      artifact: {
        degrees: [degree(outer), degree(inner)],
        composition: composed.toJSON(),
      },
    };
  }
  return { value: ["Tuple", g, h], assess, domains: { [variable]: "complex" } };
}
