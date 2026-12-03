// Logarithmic derivatives of the two entire solutions of u'' + aq x^n u = 0.
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { realOdeRequest } from "./real-ode-request.ts";
import { translate } from "./normalize-mathjson.mjs";
import { SparseRing } from "./sparse.ts";
import type { Verdict } from "./trace.ts";
import {
  format,
  rational,
  times,
  plus,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const pow = (x: string, n: number): Formula => (n === 1 ? x : ["Power", x, n]);
export function monomialRiccati(source: Record<string, unknown>) {
  const request = realOdeRequest(source);
  if (!request) return;
  const { x, y, eq } = request,
    yx = [y, x];
  if (!same(eq[1], ["D", yx, x])) return;
  const equationRing = new SparseRing([x, "Y"], "lex");
  const rhs = expand(
    equationRing,
    renameAtoms(
      translate(eq[2]),
      new Map([
        [JSON.stringify(x), x],
        [JSON.stringify(yx), "Y"],
      ]),
    ),
  );
  if (rhs?.terms.length !== 2) return;
  const square = rhs.terms.find(([[j, i]]) => j === 0 && i === 2);
  const forcing = rhs.terms.find(([[j, i]]) => j >= 1 && j <= 64 && i === 0);
  if (!square || !forcing) return;
  const a = square[1],
    aValue = literal(a);
  const [[n], q] = forcing,
    r = n + 2,
    R = BigInt(r),
    aq = times(a, q);
  const zCoef = literal(times(aq, rational(-1n, R * R))),
    dzCoef = literal(times(aq, rational(-1n, R)));
  if (aValue === undefined || zCoef === undefined || dzCoef === undefined)
    return;
  const z = mul(zCoef, pow(x, r)),
    dz = mul(dzCoef, pow(x, r - 1));
  function basis(j: 0 | 1) {
    const b = rational(R + BigInt(2 * j - 1), R);
    const F: Formula = ["Hypergeometric0F1", literal(b)!, z];
    const derivative: Formula = [
      "Divide",
      mul(dz, ["Hypergeometric0F1", literal(plus(b, [1n, 1n]))!, z]),
      literal(b)!,
    ];
    return j === 0
      ? { u: F, du: derivative }
      : { u: mul(x, F), du: ["Add", F, mul(x, derivative)] as Formula };
  }
  const first = basis(0),
    second = basis(1);
  const combine = (v: Formula, w: Formula): Formula => [
    "Add",
    mul("C1", v),
    mul("C2", w),
  ];
  const u = combine(first.u, second.u),
    du = combine(first.du, second.du);
  const value: Formula = [
    "ConditionalExpression",
    ["Divide", ["Negate", du], mul(aValue, u)],
    ["NotEqual", u, 0],
  ];
  const K = new SparseRing(["C1", "C2", "U", "V", "DU", "DV"], "lex");
  const atoms = new Map<string, string>();
  for (const [expr, key] of [
    [first.u, "U"],
    [second.u, "V"],
    [first.du, "DU"],
    [second.du, "DV"],
    ["C1", "C1"],
    ["C2", "C2"],
  ] as const)
    atoms.set(JSON.stringify(translate(expr)), key);
  const read = (v: Formula) => expand(K, renameAtoms(translate(v), atoms));
  function analyze(v: unknown) {
    if (
      !node(v, "ConditionalExpression", 2) ||
      !node(v[1], "Divide", 2) ||
      !node(v[2], "NotEqual", 2) ||
      v[2][2] !== 0
    )
      return;
    const denom = v[2][1],
      p = read(denom),
      d = read(v[1][2]),
      num = read(v[1][1]);
    if (!p?.terms.length || !d?.equals(p.scale(a)) || !num) return;
    if (
      p.terms.some(
        ([[i, j, U, V, DU, DV]]) => i + j > 1 || U + V !== 1 || DU + DV !== 0,
      )
    )
      return;
    const derivative = K.fromTerms(
      p.terms.map(([[i, j, U, V], c]) => [[i, j, 0, 0, U, V], format(c)]),
    );
    if (!derivative.scale([-1n, 1n]).equals(num)) return;
    const entry = (i: number, j: number, U: number, V: number) =>
      p.terms.find(([v]) => same(v, [i, j, U, V, 0, 0]))?.[1] ?? zero;
    const ad = times(entry(1, 0, 1, 0), entry(0, 1, 0, 1)),
      bc = times(entry(1, 0, 0, 1), entry(0, 1, 1, 0));
    return { denom, determinant: plus(ad, [-bc[0], bc[1]]) };
  }
  function assess(v: unknown): Verdict {
    const claim = analyze(v);
    if (!claim)
      return {
        status: "unchecked",
        reason:
          "The quotient, its derivative or its domain has an open obligation.",
        open: ["logarithmic_derivative_and_pole_domain"],
      };
    const artifact = {
      riccatiScale: format(a),
      monomial: [n, format(q)],
      basisInitialData: [
        [1, 0],
        [0, 1],
      ],
      basisSeries: {
        stride: r,
        ratioNumerator: format([-aq[0], aq[1]]),
        ratioDenominator: "(r(l+1)+j)(r(l+1)+j-1) for j=0,1",
      },
      wronskian: 1,
      amplitudeDeterminant: format(claim.determinant),
      nonzero: claim.denom,
      domain: "each connected component of the stated nonzero set",
      series: "https://dlmf.nist.gov/16.2.E1",
    };
    if (!claim.determinant[0])
      return {
        status: "unchecked",
        reason:
          "The branch satisfies the equation on its domain. Coverage of all projective directions remains open.",
        open: ["complete_solution_family"],
        artifact,
      };
    return {
      status: "proven",
      reason:
        "The entire basis series solve the linear equation term by term and have identity initial data. Every Riccati solution lifts locally by solving u' = −ayu with a nonzero initial value. The submitted amplitudes span both linear modes. Every zero of a nonzero mode is simple by uniqueness, so the quotient has a pole there and each zero-free component is maximal.",
      artifact,
    };
  }
  function post(v: unknown): Formula[] | undefined {
    const c = analyze(v);
    if (!c) return;
    function atOne(f: Formula): Formula {
      if (f === "C1" || f === "C2") return 1;
      return typeof f === "object" ? [f[0], ...f.slice(1).map(atOne)] : f;
    }
    // Keep the singular locus in the numerical test of the exact residual.
    return [["Divide", 0, ["Power", atOne(c.denom), 2]]];
  }
  return { value, assess, post };
}
