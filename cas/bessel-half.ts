import { realOdeRequest, secondOrderPolynomial } from "./real-ode-request.ts";
// On each regular half-line put u = sqrt(|x|) y. The half-order Bessel
// operator becomes x² (u'' + k² u) / sqrt(|x|).
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { translate } from "./normalize-mathjson.mjs";
import { literal, type Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import {
  format,
  plus,
  rational,
  times,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const node = (
  v: unknown,
  op: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === op && v.length === n + 1;
function coefficient(p: SparsePolynomial, degrees: number[]) {
  return p.terms.find(([e]) => same(e, degrees))?.[1] ?? zero;
}
export function halfOrderBessel(source: Record<string, unknown>) {
  const request = realOdeRequest(source);
  if (!request) return;
  const { x, y } = request;
  const op = secondOrderPolynomial(request);
  if (!op || op.terms.length !== 4) return;
  const lead = coefficient(op, [2, 0, 0, 1]),
    linear = coefficient(op, [1, 0, 1, 0]),
    potential = coefficient(op, [2, 1, 0, 0]),
    order = coefficient(op, [0, 1, 0, 0]);
  if (
    !lead[0] ||
    lead[0] * potential[0] <= 0n ||
    format(lead) !== format(linear) ||
    format(times(order, [-4n, 1n])) !== format(lead)
  )
    return;
  const omega2 = literal(times(potential, rational(lead[1], lead[0])));
  if (omega2 === undefined) return;
  const phase: Formula = omega2 === 1 ? x : ["Multiply", ["Sqrt", omega2], x];
  const sin: Formula = ["Sin", phase],
    cos: Formula = ["Cos", phase];
  const root: Formula = ["Sqrt", ["Abs", x]];
  const positive: Formula = ["Greater", x, 0],
    negative: Formula = ["Less", x, 0];
  const whole: Formula = ["Element", x, "RealNumbers"];
  const basis = (a: string, b: string): Formula => [
    "Divide",
    ["Add", ["Multiply", a, sin], ["Multiply", b, cos]],
    root,
  ];
  // Each tuple gives a family on the indicated connected domain, with
  // arbitrary restrictions to subintervals. The last family passes through 0.
  const value: Formula = [
    "List",
    ["Tuple", positive, basis("C1", "C2")],
    ["Tuple", negative, basis("C3", "C4")],
    ["Tuple", whole, 0],
  ];

  function branch(v: Formula, a: string, b: string) {
    if (!node(v, "Divide", 2) || !same(v[2], root)) return;
    const K = new SparseRing([a, b, "S", "T"], "lex");
    const names = new Map([
      [JSON.stringify(sin), "S"],
      [JSON.stringify(cos), "T"],
      [JSON.stringify(a), a],
      [JSON.stringify(b), b],
    ]);
    const poly = expand(K, renameAtoms(translate(v[1]), names));
    if (!poly || poly.terms.some(([[i, j, s, t]]) => i + j > 1 || s + t !== 1))
      return;
    // All surviving terms solve u'' + omega² u = 0. Check whether varying
    // the two constants spans both oscillator amplitudes.
    const ad = times(
      coefficient(poly, [1, 0, 1, 0]),
      coefficient(poly, [0, 1, 0, 1]),
    );
    const bc = times(
      coefficient(poly, [0, 1, 1, 0]),
      coefficient(poly, [1, 0, 0, 1]),
    );
    return plus(ad, [-bc[0], bc[1]]);
  }
  function analyze(v: unknown) {
    if (!node(v, "List", 3)) return;
    const tuples = v.slice(1);
    if (!tuples.every((t) => node(t, "Tuple", 2))) return;
    const on = (domain: Formula) =>
      tuples.find((t) => node(t, "Tuple", 2) && same(t[1], domain));
    const right = on(positive),
      left = on(negative),
      global = on(whole);
    if (
      !node(right, "Tuple", 2) ||
      !node(left, "Tuple", 2) ||
      !node(global, "Tuple", 2) ||
      global[2] !== 0
    )
      return;
    const r = branch(right[2], "C1", "C2"),
      l = branch(left[2], "C3", "C4");
    if (r && l) return { right: r, left: l };
  }
  function assess(v: unknown): Verdict {
    const d = analyze(v);
    if (!d)
      return {
        status: "unchecked",
        open: ["domain_families_and_residual"],
        reason:
          "Check both half-line residuals and the classical solution through the singular point.",
      };
    const artifact = {
      frequencySquared: omega2,
      operatorScale: format(lead),
      substitution: ["Multiply", root, [y, x]],
      amplitudeDeterminants: [format(d.right), format(d.left)],
      residual: 0,
      singularPoint: {
        point: 0,
        continuousRequires: "cosine coefficient zero on each side",
        differentiableRequires: "sine coefficient zero on each side",
      },
      identity: "https://dlmf.nist.gov/10.16.E1",
    };
    if (!d.right[0] || !d.left[0])
      return {
        status: "unchecked",
        open: ["complete_solution_family"],
        artifact,
        reason:
          "All submitted branches satisfy the equation. At least one half-line lacks two independent coefficients.",
      };
    return {
      status: "proven",
      artifact,
      reason:
        "On either half-line u=√|x| y solves the harmonic oscillator. Its sine and cosine basis has nonzero Wronskian and both amplitude maps have full rank. At zero boundedness eliminates the cosine mode, then differentiability eliminates the sine mode. Only the zero solution crosses zero.",
    };
  }
  function post(v: unknown) {
    return analyze(v) ? [0] : undefined;
  }
  return { value, assess, post };
}
