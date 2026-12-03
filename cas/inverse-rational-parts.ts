// Integration by parts with a rational primitive for the weight. The residual
// differential is reconstructed from the literal inverse function and its argument.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  differentiateX,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  degree,
  rationalFraction,
  rationalPolePrimitive,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { parametricConic } from "./parametric-conic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const inverse = [
  "Arctan",
  "Arctanh",
  "Arccoth",
  "Arcsec",
  "Arccsc",
  "Arcsech",
  "Arccsch",
];
const hasX = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(hasX));
const positive = (f: F): F => ["Greater", f, 0],
  nonzero = (f: F): F => ["NotEqual", f, 0];
export function inverseRationalParts(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    guards = new Map<string, F>();
  const guard = (f: F) => guards.set(JSON.stringify(f), f);
  function linear(f: F): { a: F; b: F; op: string; u: F } | undefined {
    if (!Array.isArray(f)) return;
    if (inverse.includes(f[0]) && f.length === 2)
      return { a: 0, b: 1, op: f[0], u: f[1] };
    if ((f[0] === "Multiply" || f[0] === "Add") && f.length === 3) {
      for (const [k, g] of [
        [f[1], f[2]],
        [f[2], f[1]],
      ])
        if (!hasX(k) && expand(ring, k)) {
          const atom = linear(g);
          if (atom)
            return f[0] === "Add"
              ? { ...atom, a: add(k, atom.a) }
              : { ...atom, a: mul(k, atom.a), b: mul(k, atom.b) };
        }
    }
  }
  let atom: ReturnType<typeof linear>,
    weight: F = 1;
  function collect(f: F, sign: number): boolean {
    const found = linear(f);
    if (found) {
      if (atom || sign < 0) return false;
      atom = found;
      return true;
    }
    if (Array.isArray(f) && (f[0] === "Multiply" || f[0] === "Divide")) {
      if (f[0] === "Divide") guard(nonzero(f[2]));
      return (
        collect(f[1], sign) && collect(f[2], f[0] === "Multiply" ? sign : -sign)
      );
    }
    weight = sign > 0 ? mul(weight, f) : div(weight, f);
    return true;
  }
  if (!collect(input, 1) || !atom) return;
  const { a, b, op, u } = atom;
  const P = expand(ring, u);
  if (!P || !degree(P)) return;
  const slope = polynomialFormula(differentiateX(P));
  if (slope === undefined) return;
  const R = rationalFraction(weight, ring, guards);
  if (!R) return;
  const [N, D] = R;
  // A monomial denominator makes the rational primitive an exact Laurent polynomial.
  if (D.terms.some(([v]) => v[0] !== degree(D))) return;
  const divisor = polynomialFormula(coefficientX(D, degree(D)));
  if (divisor === undefined) return;
  let V: F = 0;
  for (let i = 0; i <= degree(N); i++) {
    const c = polynomialFormula(coefficientX(N, i));
    if (c === undefined) return;
    if (c === 0) continue;
    const k = i - degree(D) + 1;
    if (k === 0) return;
    V = add(V, div(mul(c, pow("x", k)), mul(divisor, k)));
  }
  const sq = pow(u, 2);
  let multiplier: F = 1,
    den: F,
    leaf: F;
  if (op === "Arctan") {
    den = add(1, sq);
    leaf = [op, u];
  } else if (op === "Arctanh" || op === "Arccoth") {
    den = sub(1, sq);
    guard(positive(op === "Arctanh" ? den : sub(sq, 1)));
    leaf = op === "Arctanh" ? [op, u] : ["Arctanh", div(1, u)];
  } else {
    const q =
      op === "Arcsech"
        ? sub(1, sq)
        : op === "Arccsch"
          ? add(1, sq)
          : sub(sq, 1);
    guard(positive(q));
    guard(op === "Arcsech" ? positive(u) : nonzero(u));
    den = mul(u, ["Sqrt", q]);
    const sign = div(u, ["Sqrt", sq]);
    multiplier = op === "Arcsech" ? -1 : op === "Arcsec" ? sign : mul(-1, sign);
    const head =
      op === "Arcsec"
        ? "Arccos"
        : op === "Arccsc"
          ? "Arcsin"
          : op === "Arcsech"
            ? "Arccosh"
            : "Arcsinh";
    leaf = [head, div(1, u)];
  }
  const differential = div(mul(V, slope), den);
  const study =
    rationalPolePrimitive(differential, parameters) ??
    parametricConic(differential, parameters);
  if (!study) return;
  for (const p of study.premises) guard(JSON.parse(p.expression.source.text));
  const inner = study.value(),
    residual = study.assess(inner);
  if (residual.status !== "proven") return;
  const value = sub(
    mul(V, add(a, mul(b, leaf))),
    mul(mul(b, multiplier), inner),
  );
  const premises = [...guards.values()].map((f, i) => ({
    id: "inverse-parts-" + i,
    expression: mathExpression(f),
  }));
  return {
    method:
      "integrate inverse functions by parts with a rational weight primitive",
    premises,
    value: () => value,
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["inverse_parts_residual"],
          reason: "The boundary term or residual primitive differs.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "Termwise Laurent integration gives the primitive V of the weight. Differentiating the inverse function leaves the recorded rational or conic differential times a componentwise constant sign. Integration by parts cancels this term on each declared interval.",
        artifact: {
          argument: u,
          weightPrimitive: V,
          componentMultiplier: multiplier,
          residual: differential,
          reduction: residual.artifact ?? {},
        },
      };
    },
  };
}
