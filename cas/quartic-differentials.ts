import { SparsePolynomial as P, SparseRing } from "./sparse.ts";
import {
  differentiateAxis,
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import { numberValue, type Formula as F } from "./logarithmic.ts";
import {
  rational,
  plus,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { certificate } from "./chain-products.ts";
import { chartMatch } from "./regular-charts.ts";
import { plusF as add, timesF as mul, overF as div } from "./laurent-poles.ts";
const pos = (v: F): F => ["Greater", v, 0],
  sqrt = (v: F): F => ["Sqrt", v];
const sq = (v: F): F => ["Power", v, 2],
  x = "x";
const is = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function solve(columns: P[], target: P) {
  type Row = { p: P; w: Rational[] };
  const pivots = new Map<string, Row>();
  const reduce = (p: P, w: Rational[]) => {
    while (p.terms.length) {
      const [e, c] = p.terms[0],
        row = pivots.get(e.join());
      if (!row) break;
      const d = row.p.terms[0][1],
        q = times(c, rational(-d[1], d[0]));
      p = p.add(row.p.scale(q));
      w = w.map((v, i) => plus(v, times(q, row.w[i])));
    }
    return { p, w };
  };
  columns.forEach((v, i) => {
    const a = reduce(
      v,
      columns.map((_, j) => (i === j ? [1n, 1n] : zero)),
    );
    if (a.p.terms.length) pivots.set(a.p.terms[0][0].join(), a);
  });
  const result = reduce(
    target,
    columns.map(() => zero),
  );
  if (result.p.terms.length) return;
  const w = result.w.map(([n, d]): Rational => [-n, d]);
  if (
    !columns
      .reduce((v, p, i) => v.add(p.scale(w[i])), target.ring.constant(0))
      .equals(target)
  )
    return;
  return w;
}
function modSquare(p: P, Q: P) {
  let sum = p.ring.constant(0);
  for (const [[a, b], c] of p.terms)
    sum = sum.add(
      new P(p.ring, [[[a, b % 2], c]]).mul(Q.pow(Math.floor(b / 2))),
    );
  return sum;
}
function restore(v: F, names: Record<string, F>): F {
  return typeof v === "string"
    ? (names[v] ?? v)
    : typeof v === "object"
      ? [v[0], ...v.slice(1).map((a) => restore(a, names))]
      : v;
}
export function quarticDifferential(input: F, params: readonly string[]) {
  if (params.length) return;
  const Qring = new SparseRing(["u", "s"], "lex"),
    u = Qring.generator("u"),
    s = Qring.generator("s"),
    one = Qring.constant(1);
  const two = (p: P) => p.scale([2n, 1n]),
    four = (p: P) => p.scale([4n, 1n]);
  const nested = chartMatch(
    sqrt(
      add(
        add(sqrt("$k"), sqrt(x)),
        sqrt(add(add("$k", mul(2, x)), mul(sqrt("$j"), sqrt(x)))),
      ),
    ),
    input,
    [],
  );
  if (
    nested &&
    typeof nested.k === "number" &&
    nested.k > 0 &&
    nested.j === 4 * nested.k
  ) {
    const k = nested.k,
      Q = one.add(two(u)).add(two(u.pow(2))),
      M = one.add(u).add(s),
      Qp = differentiateAxis(Q, 0);
    const basis: P[] = [];
    for (let i = 0; i <= 4; i++) basis.push(u.pow(i), u.pow(i).mul(s));
    // For X=k u² and W²=M, the ansatz is 2k·input·A(u,s)/u.
    // Differentiate and clear 4s M u², then reduce s²=Q.
    const columns = basis.map((A) =>
      modSquare(
        four(s.mul(differentiateAxis(A, 0)))
          .add(two(Qp.mul(differentiateAxis(A, 1))))
          .mul(M)
          .mul(u)
          .sub(four(s.mul(M).mul(A)))
          .add(A.mul(u).mul(two(s).add(Qp))),
        Q,
      ),
    );
    const w = solve(columns, modSquare(four(s.mul(M).mul(u.pow(3))), Q));
    if (!w) return;
    const A = polynomialFormula(
      basis.reduce((s, p, i) => s.add(p.scale(w[i])), Qring.constant(0)),
    );
    if (A === undefined) return;
    const U = div(sqrt(x), sqrt(k)),
      S = sqrt(add(add(1, mul(2, U)), mul(2, sq(U))));
    const value = div(mul(mul(2 * k, input), restore(A, { u: U, s: S })), U);
    return {
      ...certificate(
        value,
        [
          ["HolomorphicExpression", input, x],
          ["HolomorphicExpression", value, x],
          ["NotEqual", x, 0],
        ],
        "solve an exact differential in a tower of two quadratic roots",
        "Set u=√x/√k, s²=1+2u+2u², W=input/k^(1/4) and M=W²=1+u+s. Positive scaling identifies both principal roots. The checked coefficient equation after clearing 4s M u² proves d(W A/u)/du=u W, hence the submitted derivative in x is the original radical on every regular component.",
        { coefficients: w.map(numberValue), numerator: A },
      ),
      complexVariable: true,
    };
  }
  if (
    !is(input, "Divide", 2) ||
    !is(input[2], "Multiply", 2) ||
    !is(input[2][2], "Sqrt", 1)
  )
    return;
  const N = input[1],
    D = input[2][1],
    Q = input[2][2][1];
  if (
    !is(N, "Add", 2) ||
    !is(N[2], "Sqrt", 1) ||
    typeof N[2][1] !== "number" ||
    N[2][1] <= 0
  )
    return;
  const k = N[2][1],
    K = Qring.constant(k),
    names = new Map<string, F>([
      ['"x"', "u"],
      [JSON.stringify(N[2]), "s"],
    ]);
  const [n, d, q] = [N, D, Q].map((f) => expand(Qring, renameAtoms(f, names)));
  if (!n || !d || !q || !q.terms.some(([e]) => e[0] === 4)) return;
  // Search C atan(g/(sqrt(V) sqrt(Q))) with g=N². Its cleared
  // derivative is linear in U=C sqrt(V) and V over Q(sqrt(k)).
  const g = n.pow(2),
    red = (p: P) => modSquare(p, K),
    left = red(
      d.mul(
        two(differentiateAxis(g, 0).mul(q)).sub(g.mul(differentiateAxis(q, 0))),
      ),
    ),
    right = red(two(n.mul(q)).scale([-1n, 1n])),
    target = red(two(n.mul(g.pow(2))));
  const weights = solve(
    [left, red(left.mul(s)), right, red(right.mul(s))],
    target,
  );
  if (!weights) return;
  const at = (i: number) =>
    add(numberValue(weights[i]), mul(numberValue(weights[i + 1]), N[2]));
  const U = at(0),
    V = at(2),
    y = sqrt(Q),
    value = mul(div(U, sqrt(V)), ["Arctan", div(sq(N), mul(sqrt(V), y))]);
  return {
    ...certificate(
      value,
      [
        pos(V),
        ["HolomorphicExpression", input, x],
        ["HolomorphicExpression", value, x],
      ],
      "recognize an arctangent differential on a quartic curve",
      "With g=N² and y²=Q, coefficient elimination verifies U D(2g′Q−gQ′)=2N(VQ+g²) modulo s²=k. This is exactly the derivative of (U/√V) atan(g/(√V y)) after clearing the original denominators.",
      { U, V, coefficients: weights.map(numberValue) },
    ),
    complexVariable: true,
  };
}
