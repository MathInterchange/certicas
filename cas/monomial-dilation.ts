import type { Formula } from "./logarithmic.ts";

// For an already recognized real monomial W(x), positive dilation keeps
// the sign of its base and the determination of the original power. This
// gives the Euler derivative on either open half-line without rewriting
// W(x) as an independently determined power with another exponent.
export function monomialDilation(
  monomial: Formula,
  degree: Formula,
  parameters: readonly string[],
) {
  let t = "t";
  while (parameters.includes(t)) t += "t";
  function dilate(f: Formula): Formula {
    if (f === "x") return ["Multiply", t, "x"];
    if (typeof f !== "object") return f;
    const [head, ...args] = f;
    return [head, ...args.map(dilate)];
  }
  return {
    on: ["NotEqual", "x", 0],
    parameter: t,
    domain: ["Greater", t, 0],
    left: dilate(monomial),
    right: ["Multiply", ["Power", t, degree], monomial],
    xTimesDerivative: ["Multiply", degree, monomial],
  };
}
