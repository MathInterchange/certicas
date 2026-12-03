// Expand a finite polynomial amplitude while keeping every denominator and
// fractional power in its original form in each integration problem.
import { circularBeta } from "./circular-beta.ts";
import { type Formula } from "./logarithmic.ts";
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import type { Verdict } from "./trace.ts";

export function circularBetaSum(input: Formula, parameters: readonly string[]) {
  const product: Formula[] = [],
    divisors: Formula[] = [];
  function collect(v: Formula) {
    if (typeof v === "object" && v.length === 3 && v[0] === "Multiply") {
      collect(v[1]);
      collect(v[2]);
    } else if (typeof v === "object" && v.length === 3 && v[0] === "Divide") {
      collect(v[1]);
      divisors.push(v[2]);
    } else product.push(v);
  }
  collect(input);
  const amplitude = product.find((v) => {
    const f =
      typeof v === "object" &&
      v[0] === "Power" &&
      typeof v[2] === "number" &&
      Number.isInteger(v[2]) &&
      v[2] > 0 &&
      v[2] <= 12
        ? v[1]
        : v;
    return typeof f === "object" && (f[0] === "Add" || f[0] === "Subtract");
  });
  if (amplitude === undefined) return;
  const atoms = new Map(parameters.map((p) => [JSON.stringify(p), p]));
  const slots = ["sineSlot", "cosineSlot"];
  if (slots.some((v) => parameters.includes(v))) return;
  let phase: Formula | undefined;
  function collectAngle(v: Formula) {
    if (typeof v !== "object") return true;
    if (v[0] === "Sin" || v[0] === "Cos") {
      if (
        v.length !== 2 ||
        (phase !== undefined && JSON.stringify(phase) !== JSON.stringify(v[1]))
      )
        return false;
      phase = v[1];
      atoms.set(JSON.stringify(v), slots[v[0] === "Sin" ? 0 : 1]);
      return true;
    }
    return v.slice(1).every(collectAngle);
  }
  if (!collectAngle(amplitude) || phase === undefined) return;
  const ring = new SparseRing([...slots, ...parameters], "lex"),
    poly = expand(ring, renameAtoms(amplitude, atoms));
  if (!poly || poly.terms.length < 2 || poly.terms.length > 24) return;
  const back = new Map(
    [...atoms].map(([key, v]) => [
      JSON.stringify(v),
      JSON.parse(key) as Formula,
    ]),
  );
  const i = product.indexOf(amplitude);
  const terms: {
    term: Formula;
    plan: NonNullable<ReturnType<typeof circularBeta>>;
  }[] = [];
  for (const [powers, coefficient] of poly.terms) {
    const monomial = polynomialFormula(
      new SparsePolynomial(ring, [[powers, coefficient]]),
    );
    if (monomial === undefined) return;
    let term = product
      .map((v, j) => (j === i ? renameAtoms(monomial, back) : v))
      .reduce<Formula>((acc, v) => (acc === 1 ? v : ["Multiply", acc, v]), 1);
    for (const d of divisors) term = ["Divide", term, d];
    const plan = circularBeta(term, parameters);
    if (!plan) return;
    terms.push({ term, plan });
  }
  const premises = [
    ...new Map(
      terms.flatMap(({ plan }) =>
        plan.premises.map(
          (p) => [JSON.stringify(p.expression), p.expression] as const,
        ),
      ),
    ).values(),
  ].map((expression, i) => ({ id: "wave-domain-" + (1 + i), expression }));
  return {
    method: "integrate a polynomial amplitude against rational circular powers",
    premises,
    value: () =>
      terms
        .map(({ plan }) => plan.value())
        .reduce((a, b): Formula => ["Add", a, b]),
    assess(candidate: Formula): Verdict {
      const moments: unknown[] = [];
      for (let j = terms.length - 1; j >= 0; j--) {
        if (
          j &&
          (typeof candidate !== "object" ||
            candidate.length !== 3 ||
            candidate[0] !== "Add")
        )
          return {
            status: "unchecked",
            reason: "The submitted sum omits a polynomial moment.",
            open: ["circular_moment_sum"],
          };
        const split =
          j && typeof candidate === "object" ? candidate : undefined;
        const proof = terms[j].plan.assess(split ? split[2] : candidate);
        if (proof.status !== "proven") return proof;
        moments.unshift({
          integrand: terms[j].term,
          certificate: proof.artifact,
        });
        if (split) candidate = split[1];
      }
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Exact polynomial expansion gives the displayed integrands with their original divisors. Each submitted moment differentiates to its own term on the common source domain. Finite linearity gives the derivative of their sum.",
        artifact: { amplitude, moments },
      };
    },
  };
}
