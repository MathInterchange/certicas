import { factor as decompose } from "../prototypes/polynomial-factorization/factor.ts";
import type { PolynomialElement } from "../prototypes/polynomial-factorization/rings.ts";
import { makeTrace, type Verdict } from "./trace.ts";
import cePackage from "../prototypes/polynomial-factorization/node_modules/@cortex-js/compute-engine/package.json" with { type: "json" };

export async function polynomialResult(f: PolynomialElement) {
  const result = decompose(f),
    a = result.assessment;
  const raw = "raw" in result ? result.raw : a;
  const source = {
    syntax: "coefficient-vector-json",
    text: JSON.stringify(f.toJSON()),
  };
  const input = { latex: polynomialLatex(f), source };
  const value = {
    unit: result.unit?.toJSON(),
    factors: result.factors?.map((g) => ({
      factor: g.factor.toJSON(),
      multiplicity: g.multiplicity,
    })),
  };
  const latex =
    result.factors && result.unit
      ? [
          coefficientLatex(result.unit.toJSON()),
          ...result.factors.map(
            (g) =>
              "\\left(" +
              polynomialLatex(g.factor) +
              "\\right)^{" +
              g.multiplicity +
              "}",
          ),
        ].join("\\,")
      : "\\text{unresolved}";
  let verdict: Verdict;
  if (a.identity === "refuted")
    verdict = {
      status: "refuted",
      reason: "Polynomial coefficients disagree, witnessed by exact evaluation",
      artifact: a,
    };
  else if (a.factorization === "complete")
    verdict = {
      status: "proven",
      reason:
        "Exact reconstruction and irreducibility over the stated coefficient field",
      artifact: a,
    };
  else
    verdict = {
      status: "unchecked",
      reason: a.reason ?? "Completeness remains open",
      open: ["complete_factorization"],
      artifact: a,
    };
  const ce = result.engine === "compute-engine";
  const receipt = {
    id: "producer",
    engine: ce ? "Compute Engine" : "checked-cas",
    version: ce ? cePackage.version : "0.1.0",
    command:
      "command" in result
        ? JSON.stringify(result.command)
        : "factor(" + source.text + ")",
    representation: ce ? "MathJSON" : "power basis",
  };
  const trace = await makeTrace(
    input,
    {
      latex,
      source: {
        syntax: "polynomial-factorization-json",
        text: JSON.stringify(value),
      },
    },
    raw,
    receipt,
    "factor",
    "complete_irreducible_factorization",
    verdict,
    "exact polynomial product and field-specific irreducibility",
  );
  return { value, trace };
}
function coefficientLatex(c: string | readonly [string, string]): string {
  if (typeof c !== "string")
    return "\\left[" + c.map((k) => coefficientLatex(k)).join(",") + "\\right]";
  const [n, d] = c.split("/");
  return d ? "\\frac{" + n + "}{" + d + "}" : n;
}
function polynomialLatex(f: PolynomialElement) {
  const v = "\\mathit{" + f.parent.variable.replaceAll("_", "\\_") + "}";
  return (
    f.coefficients
      .flatMap((c, i) =>
        c === "0"
          ? []
          : [
              coefficientLatex(c) +
                (i === 0 ? "" : v + (i === 1 ? "" : "^{" + i + "}")),
            ],
      )
      .join("+")
      .replaceAll("+-", "-") || "0"
  );
}
