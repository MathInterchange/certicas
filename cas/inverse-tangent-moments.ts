// Polynomial moments of atan(c*x^k) and atanh(c*x^k).
import { type Formula, numberValue } from "./logarithmic.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { realHalfPower } from "./quadratic-radical.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

function inverse(f: Formula): readonly [string, ...Formula[]] | undefined {
  if (typeof f !== "object") return;
  if (f.length === 2 && (f[0] === "Arctan" || f[0] === "Arctanh")) return f;
  for (const arg of f.slice(1)) {
    const found = inverse(arg);
    if (found) return found;
  }
}
function degree(f: Formula) {
  if (f === "x") return 2;
  if (
    typeof f === "object" &&
    f[0] === "Power" &&
    f.length === 3 &&
    f[1] === "x" &&
    typeof f[2] === "number" &&
    Number.isInteger(f[2])
  )
    return 2 * f[2];
  const half = realHalfPower(f);
  return half?.Q === "x" ? half.twice : undefined;
}
const frac = (a: number, b: number) =>
  numberValue(rational(BigInt(a), BigInt(b)));
const times = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const power = (u: Formula, n: number): Formula =>
  n === 1 ? u : ["Power", u, n];
// J_n integrates u^n/(1±u²), with J_n(0)=0 on the principal branch.
function rationalMoment(
  u: Formula,
  angle: Formula,
  n: number,
  circular: boolean,
): Formula {
  let J: Formula = angle;
  if (n % 2) {
    const denominator: Formula = [
      circular ? "Add" : "Subtract",
      1,
      power(u, 2),
    ];
    J = times(frac(circular ? 1 : -1, 2), ["Ln", denominator]);
  }
  for (let i = 2 + (n % 2); i <= n; i += 2) {
    const monomial = times(frac(1, i - 1), power(u, i - 1));
    J = circular ? ["Subtract", monomial, J] : ["Subtract", J, monomial];
  }
  return J;
}
export function inverseTangentMoments(
  input: Formula,
  parameters: readonly string[],
) {
  const angle = inverse(input);
  if (!angle) return;
  const [head, u] = angle;
  const ring = new SparseRing(["x", ...parameters], "lex");
  let twiceK = degree(u);
  let scale: Formula = 1;
  if (
    twiceK === undefined &&
    typeof u === "object" &&
    u[0] === "Multiply" &&
    u.length === 3
  ) {
    for (const [c, v] of [
      [u[1], u[2]],
      [u[2], u[1]],
    ]) {
      const C = expand(ring, c);
      if (C && C.terms.every(([e]) => e[0] === 0)) {
        twiceK = degree(v);
        scale = c;
        break;
      }
    }
  }
  if (twiceK === undefined || twiceK < 1 || twiceK > 32) return;
  // Expand in a fresh generator so repeated occurrences retain the same angle.
  const slot = "inverseTangentValue";
  if (parameters.includes(slot)) return;
  const names = new Map<string, Formula>(
    ring.variables.map((name) => [JSON.stringify(name), name]),
  );
  names.set(JSON.stringify(angle), slot);
  const extended = new SparseRing([...ring.variables, slot], "lex");
  const source = expand(extended, renameAtoms(input, names));
  if (
    !source ||
    !source.terms.some(([e]) => e.at(-1) === 1) ||
    source.terms.some(([e]) => e[e.length - 1] > 1 || e[0] > 32)
  )
    return;
  const circular = head === "Arctan";
  const sq: Formula = ["Power", u, 2];
  const z: Formula = circular ? ["Negate", sq] : sq;
  const moments: { degree: number; beta: Formula }[] = [];
  let value: Formula = 0;
  for (const [e, c] of source.terms) {
    const d = e[0] + 1;
    const powers = e.slice(0, -1).map((n, i) => (i === 0 ? 0 : n));
    const coeff = polynomialFormula(new SparsePolynomial(ring, [[powers, c]]));
    if (coeff === undefined) return;
    const normalized = times(coeff, frac(1, d));
    const xd = power("x", d);
    let term = times(normalized, xd);
    if (e.at(-1) === 1) {
      // The derivative of x^d*u*2F1(1,b;b+1;z) is
      // (d+k)*x^(d-1)*u/(1-z), since b=(d+k)/(2k).
      const beta = frac(2 * d + twiceK, 2 * twiceK);
      const n = (2 * d) / twiceK;
      if (Number.isInteger(n)) {
        const moment = rationalMoment(u, angle, n, circular);
        const correction: Formula =
          scale === 1 ? moment : ["Divide", moment, power(scale, n)];
        const moving: Formula = ["Subtract", times(xd, angle), correction];
        term = times(
          normalized,
          typeof scale === "number"
            ? scale === 0
              ? 0
              : moving
            : ["Which", ["Equal", scale, 0], 0, "True", moving],
        );
      } else {
        const H: Formula = [
          "Hypergeometric2F1",
          1,
          beta,
          frac(2 * d + 3 * twiceK, 2 * twiceK),
          z,
        ];
        term = times(term, [
          "Subtract",
          angle,
          times(times(frac(twiceK, 2 * d + twiceK), u), H),
        ]);
      }
      moments.push({ degree: d, beta });
    }
    value = value === 0 ? term : ["Add", value, term];
  }
  const coefficientTable = source.toJSON();
  const premises: {
    id: string;
    expression: ReturnType<typeof mathExpression>;
  }[] = [];
  if (twiceK % 2)
    premises.push({
      id: "real-root-domain",
      expression: mathExpression(["GreaterEqual", "x", 0]),
    });
  if (!circular)
    premises.push({
      id: "real-inverse-domain",
      expression: mathExpression(["Less", ["Abs", u], 1]),
    });
  const expected = JSON.stringify(value);
  function assess(candidate: Formula): Verdict {
    if (expected !== JSON.stringify(candidate))
      return {
        status: "unchecked",
        open: ["inverse_tangent_moment_derivative"],
        reason:
          "The submitted function differs from the checked integration-by-parts expansion.",
      };
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      artifact: {
        argument: u,
        twiceDegree: twiceK,
        moments,
        coefficientTable,
      },
      reason:
        "Integration by parts reduces integer d/k to repeated division of u^(d/k) by 1±u², with the original zero scale handled separately. Other degrees give the Gauss moment with coefficient beta/(beta+j). Differentiation cancels the denominator degree by degree. Real continuation holds for z<1 on the declared branch. At zero the correction is O(x^d u) and the original integrand is continuous, including the stationary case.",
    };
  }
  return {
    method: "polynomial moments of a principal inverse tangent",
    value: (): Formula => JSON.parse(expected),
    premises,
    assess,
  };
}
