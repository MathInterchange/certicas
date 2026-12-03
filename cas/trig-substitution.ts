import {
  checkLogs,
  literal,
  polynomial,
  proposeLogs,
  rationalDenominator,
  type Formula,
} from "./logarithmic.ts";
import { quadraticArctangent } from "./quadratic-arctangent.ts";
import {
  format,
  rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { latex } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function node(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === h && f.length === n + 1;
}
// Treat exact occurrences of g(x) as the new indeterminate. The original
// independent variable must not occur anywhere else after substitution.
export function pullCoordinate(f: Formula, g: Formula): Formula | undefined {
  if (same(f, g)) return "x";
  if (f === "x") return;
  if (typeof f !== "object") return f;
  const args = f.slice(1).map((a) => pullCoordinate(a, g));
  if (args.some((a) => a === undefined)) return;
  return [f[0], ...(args as Formula[])];
}
export function pushCoordinate(f: Formula, g: Formula): Formula {
  if (f === "x") return g;
  return typeof f === "object"
    ? [f[0], ...f.slice(1).map((a) => pushCoordinate(a, g))]
    : f;
}
export function trigSubstitution(input: Formula) {
  if (!node(input, "Divide", 2)) return;
  const [, numerator, denominator] = input;
  const factors = node(numerator, "Multiply", 2)
    ? [
        [numerator[1], numerator[2]],
        [numerator[2], numerator[1]],
      ]
    : [[numerator, 1 as Formula]];
  for (const [wave, amplitude] of factors) {
    if (!node(wave, "Sin", 1) && !node(wave, "Cos", 1)) continue;
    const phase = polynomial(wave[1]);
    if (phase?.length !== 2 || !phase[1][0]) continue;
    const g: Formula = [wave[0] === "Cos" ? "Sin" : "Cos", wave[1]],
      a = pullCoordinate(amplitude, g),
      q = pullCoordinate(denominator, g);
    if (a === undefined || q === undefined) continue;
    const [n, d] = phase[1],
      scale = literal(rational(wave[0] === "Cos" ? d : -d, n));
    if (scale === undefined) continue;
    const inner = rationalDenominator([
      "Divide",
      scale === 1 ? a : ["Multiply", scale, a],
      q,
    ]);
    if (!inner) continue;
    const arc = quadraticArctangent(inner);
    if (!arc && inner.rest.length !== 1) continue;
    const source = arc ?? {
      value: () => proposeLogs(inner, true),
      assess: (v: Formula) => checkLogs(inner, v),
    };
    const poles = inner.roots.map((r, i) => ({ id: "nonzero-" + (i + 1), r }));
    const reachable = poles.filter(({ r: [p, q] }) => p >= -q && p <= q);
    const premises = reachable.map(({ r, id }) => ({
      id,
      expression: {
        latex: latex(g) + "\\ne " + latex(literal(r)!),
        source: {
          syntax: "MathJSON",
          text: JSON.stringify(["NotEqual", g, literal(r)]),
        },
      },
    }));
    function assess(candidate: Formula): Verdict {
      const reduced = pullCoordinate(candidate, g),
        proof = reduced === undefined ? undefined : source.assess(reduced);
      if (proof?.status !== "proven")
        return {
          status: "unchecked",
          reason:
            "The proposed composition lacks a checked derivative on the preimage of the pole-free domain.",
          open: ["composed_rational_derivative"],
        };
      return {
        status: "proven",
        used: reachable.map((p) => p.id),
        reason:
          "The exact rational primitive composes with a smooth trigonometric function of an affine phase. Its chain factor recovers the original numerator. The trigonometric range excludes every pole outside [-1,1].",
        artifact: {
          substitution: g,
          slope: format(phase![1]),
          excludedValues: reachable.map((p) => format(p.r)),
          rangeDischarges: poles
            .filter((p) => !reachable.includes(p))
            .map((p) => format(p.r)),
          innerCertificate: proof.artifact,
          constants: "independent on each component of the preimage",
        },
      };
    }
    return {
      value() {
        const F = source.value();
        return F === undefined ? undefined : pushCoordinate(F, g);
      },
      assess,
      premises,
      method: "trigonometric substitution and rational partial fractions",
    };
  }
}
