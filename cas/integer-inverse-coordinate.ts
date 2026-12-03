import { polynomialEuler } from "./polynomial-euler.ts";
import type { Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

// Specialize a monomial inside an inverse angle over the polynomial checker's
// supported degrees. Each branch has its own proof and chart.
export function integerInverseCoordinate(
  input: F,
  parameters: readonly string[],
) {
  const axes = new Set<string>();
  function visit(f: F, inside = false) {
    if (typeof f !== "object") return;
    if (
      inside &&
      f[0] === "Power" &&
      f[1] === "x" &&
      typeof f[2] === "string" &&
      parameters.includes(f[2])
    )
      axes.add(f[2]);
    for (const t of f.slice(1))
      visit(t, inside || ["Arctan", "Arctanh", "Arccot"].includes(f[0]));
  }
  visit(input);
  if (axes.size !== 1) return;
  const [n] = axes;
  const arms: F[] = [],
    domains: F[] = [],
    degrees: F[] = [];
  let complexVariable = true;
  function branch(k: number, d: number) {
    const degree: F = d === 1 ? k : ["Divide", k, d];
    const coordinate: F = d === 1 ? "x" : ["Sqrt", "x"];
    function specialize(f: F): F {
      if (f === n) return degree;
      if (f === "x") return d === 1 ? "x" : ["Power", "x", d];
      if (typeof f !== "object") return f;
      if (f[0] === "Power" && f[1] === "x" && f[2] === n)
        return ["Power", "x", k];
      return [f[0], ...f.slice(1).map(specialize)];
    }
    function restore(f: F): F {
      if (f === "x") return coordinate;
      return typeof f !== "object" ? f : [f[0], ...f.slice(1).map(restore)];
    }
    const body = specialize(input);
    const inner = polynomialEuler(
      d === 1 ? body : ["Multiply", ["Multiply", 2, "x"], body],
      parameters.filter((p) => p !== n),
    );
    if (!inner) return;
    const value = inner.value();
    if (inner.assess(value).status !== "proven") return;
    complexVariable &&= inner.complexVariable;
    const condition: F = ["Equal", n, degree];
    const chart: F[] = inner.premises.map((p) =>
      restore(JSON.parse(p.expression.source.text)),
    );
    if (d === 2) chart.push(["Greater", ["Re", "x"], 0]);
    degrees.push(degree);
    domains.push(["And", condition, ...chart]);
    arms.push(condition, restore(value));
  }
  for (let k = 1; k <= 8; k++) branch(k, 1);
  for (let k = 1; k <= 7; k += 2) branch(k, 2);
  if (!degrees.length) return;
  const value: F = ["Which", ...arms];
  const premises = [
    {
      id: "inverse-degree-chart",
      expression: mathExpression(["Or", ...domains]),
    },
  ];
  return {
    method: "integrate inverse-angle monomials by bounded polynomial degree",
    complexVariable,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      return JSON.stringify(v) === JSON.stringify(value)
        ? {
            status: "proven",
            used: ["inverse-degree-chart"],
            reason:
              "The domain is the disjoint union of the listed degrees and their polynomial Euler charts. For half-integer degrees k/2, put x=t² on the principal square-root branch. Then x^(k/2)=t^k and dx=2t dt. Substitution in the full original integrand, multiplication by the Jacobian, and restoration of t=√x give each checked coefficient-block primitive.",
            artifact: { parameter: n, degrees },
          }
        : {
            status: "unchecked",
            open: ["piecewise_polynomial_coefficients"],
            reason:
              "The submitted degree selection or its primitive differs from the checked branches.",
          };
    },
  };
}
