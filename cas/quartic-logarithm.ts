import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import {
  format,
  one,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  typeof f === "object" && Array.isArray(f) && f[0] === h && f.length === n + 1;
function coefficient(p: SparsePolynomial, n: number) {
  return p.terms.find(([[k]]) => k === n)?.[1] ?? zero;
}
export function quarticLogarithm(input: Formula) {
  if (
    !node(input, "Divide", 2) ||
    input[1] !== "x" ||
    !node(input[2], "Sqrt", 1)
  )
    return;
  const root = input[2],
    P = root[1],
    R = new SparseRing(["x"], "lex"),
    x = R.generator("x"),
    p = expand(R, P);
  if (!p || p.terms[0]?.[0][0] !== 4 || format(p.terms[0][1]) !== "1") return;
  const halfDerivative = differentiateX(p).scale([1n, 2n]);
  const h = (v: SparsePolynomial) =>
    p.mul(differentiateX(v)).add(halfDerivative.mul(v));
  // Look for a logarithmic derivative on y²=P. The leading degrees force
  // deg U=d and deg V=d−2 in U'=d xV, P V'+P'V/2=d xU.
  const x3 = x.pow(3);
  for (let d = 2; d <= 24; d++) {
    const k = [BigInt(d), 1n] as const,
      scale = [1n, BigInt(d)] as const;
    const residual = (v: SparsePolynomial) => {
      const q = h(v);
      return x
        .mul(differentiateX(q))
        .sub(q)
        .sub(x3.mul(v).scale(times(k, k)));
    };
    let v = x.pow(d - 2);
    for (let j = d - 3; j >= 0; j--) {
      const correction = times(
        coefficient(residual(v), j + 3),
        rational(1n, BigInt(d * d - (j + 2) ** 2)),
      );
      v = v.add(x.pow(j).scale(correction));
    }
    if (residual(v).terms.length) continue;
    const u = h(v).quotient(x)?.scale(scale);
    if (!u) continue;
    const norm = u.pow(2).sub(p.mul(v.pow(2)));
    if (norm.terms.length !== 1 || norm.terms[0][0][0] !== 0) continue;
    const U = polynomialFormula(u),
      V = polynomialFormula(v);
    if (U === undefined || V === undefined) return;
    const value: Formula = [
      "Divide",
      ["Ln", ["Abs", ["Add", U, ["Multiply", V, root]]]],
      d,
    ];
    function assess(raw: Formula): Verdict {
      const open: Verdict = {
        status: "unchecked",
        reason:
          "The logarithmic derivative and nonvanishing of the submitted argument remain to be established.",
        open: ["quartic_logarithmic_derivative"],
      };
      let f = raw,
        c: Rational = one;
      if (node(f, "Add", 2)) {
        if (scalar(f[1])) f = f[2];
        else if (scalar(f[2])) f = f[1];
      }
      if (node(f, "Divide", 2)) {
        const q = scalar(f[2]);
        if (!q?.[0]) return open;
        c = rational(q[1], q[0]);
        f = f[1];
      } else if (node(f, "Multiply", 2)) {
        const q = scalar(f[1]);
        if (!q) return open;
        c = q;
        f = f[2];
      }
      if (!node(f, "Ln", 1) || !node(f[1], "Abs", 1)) return open;
      const S = new SparseRing(["x", "Y"], "lex"),
        atoms = new Map<string, Formula>([
          [JSON.stringify("x"), "x"],
          [JSON.stringify(root), "Y"],
        ]);
      const z = expand(S, renameAtoms(f[1][1], atoms));
      if (!z || z.terms.some(([[, j]]) => j > 1)) return open;
      const part = (j: number) =>
        new SparsePolynomial(
          R,
          z.terms.filter(([[, h]]) => h === j).map(([[i], q]) => [[i], q]),
        );
      const a = part(0),
        b = part(1),
        N = a.pow(2).sub(p!.mul(b.pow(2)));
      if (
        N.terms.length !== 1 ||
        N.terms[0][0][0] !== 0 ||
        !differentiateX(a).scale(c).equals(x.mul(b)) ||
        !h(b).scale(c).equals(x.mul(a))
      )
        return open;
      return {
        status: "proven",
        reason:
          "On each component P(x)>0 the square root is differentiable. The nonzero constant norm proves the logarithm argument never vanishes. Clearing the root in the logarithmic derivative gives the two checked polynomial identities.",
        artifact: {
          radicand: P,
          norm: format(N.terms[0][1]),
          scale: format(c),
          rationalPart: a.toJSON(),
          radicalCoefficient: b.toJSON(),
          constants: "one per connected component",
        },
      };
    }
    return {
      method: "integrate on a quartic by a logarithmic derivative",
      value: () => value,
      assess,
      premises: [],
    };
  }
}
