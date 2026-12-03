import {
  differentiateX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

function is(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === h && f.length === n + 1;
}
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);

export function fresnelSubstitution(
  input: Formula,
  parameters: readonly string[],
) {
  if (!is(input, "Multiply", 2) || parameters.includes("Pi")) return;
  const [f, t] =
    is(input[1], "FresnelC", 1) || is(input[1], "FresnelS", 1)
      ? [input[1], input[2]]
      : [input[2], input[1]];
  if (!is(f, "FresnelC", 1) && !is(f, "FresnelS", 1)) return;
  if (!is(t, f[0] === "FresnelC" ? "Cos" : "Sin", 1)) return;
  const fresnel = f[0];
  const ring = new SparseRing(["x", ...parameters, "Pi"], "lex");
  const g = expand(ring, f[1]),
    phase = expand(ring, t[1]);
  if (!g || !phase || g.terms.some(([v]) => v[0] > 1 || v.at(-1)! > 0)) return;
  if (!phase.scale([2n, 1n]).equals(g.pow(2).mul(ring.generator("Pi")))) return;
  const slope = differentiateX(g),
    s = polynomialFormula(slope);
  if (s === undefined) return;
  const flat: Formula = ["Equal", s, 0],
    constant: Formula = ["Multiply", "x", input];
  function value(): Formula {
    return [
      "Which",
      flat,
      constant,
      "True",
      ["Divide", ["Power", f, 2], ["Multiply", 2, s!]],
    ];
  }
  function assess(candidate: Formula): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason:
        "The candidate has an unresolved Fresnel substitution or slope branch.",
      open: [id],
    });
    if (is(candidate, "Divide", 2)) {
      const divisor = expand(ring, candidate[2]);
      // Every monomial must vanish without assigning a value to pi.
      if (
        divisor &&
        divisor.terms.every(([v]) => v.slice(0, -1).some((e) => e > 0))
      )
        return {
          status: "refuted",
          reason:
            "The original integrand is defined at the all-zero real assignment, where the candidate divides by zero.",
          artifact: { domain: "real entire factors", divisor: "0" },
          point: Object.fromEntries(
            ["x", ...parameters].map((p) => [
              p,
              { numerator: "0", denominator: "1" },
            ]),
          ),
        };
    }
    if (
      !is(candidate, "Which", 4) ||
      !same(candidate[1], flat) ||
      candidate[3] !== "True" ||
      !same(candidate[2], constant)
    )
      return open("zero_slope_branch");
    const regular = candidate[4];
    if (
      !is(regular, "Divide", 2) ||
      !is(regular[1], "Power", 2) ||
      !same(regular[1][1], f) ||
      regular[1][2] !== 2
    )
      return open("fresnel_square_derivative");
    const denominator = expand(ring, regular[2]);
    if (!denominator?.equals(slope.scale([2n, 1n])))
      return open("slope_cancellation");
    return {
      status: "proven",
      reason:
        "The derivative of the submitted Fresnel square recovers the two input factors. Its denominator cancels twice the affine slope where nonzero. At zero slope both factors are constant.",
      artifact: { phaseIdentity: "2 phase = pi g^2", slope: s, fresnel },
    };
  }
  return {
    value,
    assess,
    method: "differentiate the Fresnel square on both slope branches",
  };
}
