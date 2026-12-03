// A polynomial graph y=g(x) gives the converse to the general RUR lifting
// implication: every solution must lie on the graph and annul the eliminant.
import { assessRurLifting } from "./rur.mjs";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { numberValue, type Formula } from "./logarithmic.ts";
import {
  zero,
  format,
  rational,
  quotientRemainder,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const open = (id: string): Verdict => ({
  status: "unchecked",
  reason:
    "The proposed complex solution tuples leave an algebraic root or lifting obligation open.",
  open: [id],
});
function dense(p: SparsePolynomial) {
  const coeff: Rational[] = Array((p.terms[0]?.[0][0] ?? 0) + 1).fill(zero);
  for (const [[i], c] of p.terms) coeff[i] = c;
  return coeff;
}
export function graphSolutions(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "premises", "domains"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command);
  if (
    !node(cmd, "Solve", 2) ||
    !node(cmd[1], "List", 2) ||
    !node(cmd[2], "List", 2)
  )
    return;
  const [, x, y] = cmd[2],
    [, l, r] = cmd[1];
  if (
    typeof x !== "string" ||
    typeof y !== "string" ||
    x === y ||
    ![x, y].every((s) => /^[a-z][a-z0-9]*$/.test(s)) ||
    !node(l, "Equal", 2) ||
    !node(r, "Equal", 2)
  )
    return;
  const d = source.domains as Record<string, unknown> | undefined;
  if (
    !d ||
    d[x] !== "complex" ||
    d[y] !== "complex" ||
    Object.keys(d).length !== 2
  )
    return;
  for (const [graph, curve] of [
    [l, r],
    [r, l],
  ]) {
    for (const [parameter, dependent] of [
      [x, y],
      [y, x],
    ]) {
      const other =
        graph[1] === dependent
          ? graph[2]
          : graph[2] === dependent
            ? graph[1]
            : undefined;
      if (other === undefined) continue;
      const R = new SparseRing([parameter], "lex"),
        G = expand(R, other);
      if (!G) continue;
      const original: Formula = ["Subtract", curve[1], curve[2]];
      const sub = new Map<string, Formula>([
        [JSON.stringify(parameter), parameter],
        [JSON.stringify(dependent), other],
      ]);
      const P = expand(R, renameAtoms(original, sub));
      if (
        !P ||
        !P.terms.length ||
        P.terms[0][0][0] < 1 ||
        P.terms[0][0][0] > 16
      )
        continue;
      const [n, b] = P.terms[0][1],
        monic = P.scale(rational(b, n)),
        coeff = dense(monic),
        degree = coeff.length - 1;
      const terms = coeff.map(numberValue),
        lift = polynomialFormula(G);
      if (lift === undefined) continue;
      const idx = parameter === x ? 0 : 1;
      const rootSignature = JSON.stringify(["List", ...terms]);
      const map = {
        vars: [x, y],
        linear_form: [],
        parameter_index: idx + 1,
        elim: coeff.map(format),
        denom: ["1"],
        param: [dense(G).map(format)],
      };
      const verification = assessRurLifting(
        {
          command: [
            "RationalUnivariateRepresentation",
            ["List", original, ["Subtract", dependent, other]],
            ["List", x, y],
            "RationalNumbers",
          ],
          domains: d,
        },
        map,
      );
      const lifting =
        "artifact" in verification ? verification.artifact : undefined;
      if (
        !lifting ||
        typeof lifting !== "object" ||
        !("liftingIdentities" in lifting) ||
        lifting.liftingIdentities !== "proven"
      )
        continue;
      const makeRoot = (i: number): Formula => [
          "RootOf",
          ["List", ...terms],
          i,
        ],
        indexTerm = (t: Formula): Formula[] =>
          idx === 0
            ? [t, renameAtoms(lift, new Map([[JSON.stringify(parameter), t]]))]
            : [renameAtoms(lift, new Map([[JSON.stringify(parameter), t]])), t];
      const value: Formula = [
        "Set",
        ...Array.from(
          { length: degree },
          (_, i): Formula => ["Tuple", ...indexTerm(makeRoot(i + 1))],
        ),
      ];
      function assess(raw: Formula): Verdict {
        const v = translate(raw);
        if (!Array.isArray(v) || !["Set", "List"].includes(v[0]))
          return open("algebraic_solution_set");
        const indices = new Set<number>();
        for (const t of v.slice(1)) {
          if (!node(t, "Tuple", 2)) return open("coordinate_order");
          const z = t[1 + idx];
          if (
            !node(z, "RootOf", 2) ||
            JSON.stringify(z[1]) !== rootSignature ||
            typeof z[2] !== "number" ||
            !Number.isInteger(z[2]) ||
            z[2] < 1 ||
            z[2] > degree
          )
            return open("eliminant_and_root_index");
          const otherCoordinate = expand(
            R,
            renameAtoms(t[2 - idx], new Map([[JSON.stringify(z), parameter]])),
          );
          if (!otherCoordinate || otherCoordinate.terms[0]?.[0][0] > 64)
            return open("coordinate_in_quotient_ring");
          const rem = quotientRemainder(
            dense(otherCoordinate.sub(G!)),
            coeff,
          ).remainder;
          if (rem.some((c) => c[0])) return open("lifting_residual");
          indices.add(z[2]);
        }
        if (indices.size !== degree) return open("all_complex_roots");
        return {
          status: "proven",
          reason:
            "One original equation explicitly determines the other coordinate. Substitution into the remaining equation gives the monic eliminant up to a nonzero rational factor, proving the converse to lifting. Its derivative is coprime to it, so its degree counts distinct complex roots. All indices occur and every submitted coordinate has zero lifting residual modulo the eliminant.",
          artifact: {
            eliminant: map.elim,
            parameter,
            squarefree: true,
            degree,
            coordinateMap: map.param[0],
            lifting,
            coveredIndices: [...indices].sort((a, b) => a - b),
          },
        };
      }
      return { value, assess, domains: d };
    }
  }
}
