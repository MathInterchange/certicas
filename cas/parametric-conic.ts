// Rational pullback on the positive real sheet of y²=c+b x+a x².
// The pole coordinate is locally bound in the two coefficient polynomials.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing, SparsePolynomial as Poly } from "./sparse.ts";
import {
  expand,
  polynomialFormula,
  coefficientX,
} from "./polynomial-primitive.ts";
import { realHalfPower } from "./quadratic-radical.ts";
import {
  rationalFraction,
  coefficients,
  poleSum,
  degree,
  poleStudy,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";

const choose = (test: F, yes: F, no: F): F => ["Which", test, yes, "True", no];
const sqrt = (v: F): F => ["Sqrt", v];
const neg = (v: F) => mul(-1, v);
const nonzero = (v: F): F => ["NotEqual", v, 0];
const positive = (v: F): F => ["Greater", v, 0];
function polynomialIn(p: Poly, x: F, den: F = 1): F {
  const n = degree(p);
  let out: F = 0;
  for (let j = 0; j <= n; j++) {
    const c = polynomialFormula(coefficientX(p, j));
    if (c === undefined) throw new RangeError("Coefficient budget");
    if (c !== 0) out = add(out, mul(c, mul(pow(x, j), pow(den, n - j))));
  }
  return out;
}
export function parametricConic(
  input: F,
  parameters: readonly string[],
  method: "euler" | "half-angle" = "euler",
) {
  const t = "poleCoordinate";
  if (parameters.includes(t)) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    X = ring.generator("x"),
    one = ring.constant(1);
  const guards = new Map<string, F>(),
    positiveRoots = new Map<string, F>();
  const sourceRadicands: Poly[] = [];
  let Q = one,
    N = one,
    D = one,
    seen = false;
  function split(f: F, k: number): boolean {
    if (
      typeof f === "object" &&
      f.length === 3 &&
      ["Multiply", "Divide"].includes(f[0])
    ) {
      if (f[0] === "Divide" && typeof f[2] !== "number")
        guards.set(JSON.stringify(f[2]), nonzero(f[2]));
      return split(f[1], k) && split(f[2], f[0] === "Divide" ? -k : k);
    }
    const half = realHalfPower(f);
    if (half) {
      const q = expand(ring, half.Q);
      if (!q || !degree(q) || Math.abs(half.twice) > 20) return false;
      seen = true;
      sourceRadicands.push(q);
      positiveRoots.set(JSON.stringify(half.Q), positive(half.Q));
      const e = (half.twice * k - 1) / 2;
      if (e >= 0) N = N.mul(q.pow(e));
      else D = D.mul(q.pow(-e));
      Q = Q.mul(q);
      return true;
    }
    if (typeof f === "object" && f[0] === "Power" && f[2] === -1) {
      guards.set(JSON.stringify(f[1]), nonzero(f[1]));
      return split(f[1], -k);
    }
    const frac = rationalFraction(f, ring, guards);
    if (!frac) return false;
    const [n, d] = frac;
    if (k < 0) {
      if (!n.terms.length) return false;
      if (typeof f !== "number") guards.set(JSON.stringify(f), nonzero(f));
    }
    N = N.mul(k > 0 ? n : d);
    D = D.mul(k > 0 ? d : n);
    return true;
  }
  if (!split(input, 1) || !seen || !Q.terms.length) return;
  const assumptions = [...positiveRoots.values(), ...guards.values()];
  // A positive source radicand can be an exact square factor of the
  // combined curve, including when another radicand contains it implicitly.
  for (const factor of sourceRadicands) {
    const square = factor.pow(2);
    while (degree(Q) >= degree(square)) {
      const remaining = Q.quotient(square);
      if (!remaining) break;
      N = N.mul(factor);
      Q = remaining;
    }
  }
  if (!degree(Q)) {
    const scale = polynomialFormula(Q);
    const [n, d] = [N, D].map(coefficients);
    if (scale === undefined || !n || !d) return;
    return poleStudy(
      mul(sqrt(scale), poleSum(n, d, "x")),
      assumptions,
      "remove positive square factors before partial fractions",
      "Exact polynomial division extracts positive source radicands in pairs. Their product times the positive constant square root recovers the submitted determination.",
      { numerator: n, denominator: d, remainingRadicand: scale },
    );
  }
  // On x>0 pull the even monomial square out of a radicand with a zero at the origin.
  const val = Math.min(...Q.terms.map(([v]) => v[0])),
    halfOrder = Math.floor(val / 2);
  if (halfOrder) {
    const reduced = Q.quotient(X.pow(2 * halfOrder));
    if (!reduced) return;
    Q = reduced;
    N = N.mul(X.pow(halfOrder));
    if (halfOrder % 2) assumptions.push(positive("x"));
  }
  let coordinate: F = "x";
  // u=x^j is useful exactly when x*N/D is rational in x^j.
  if (degree(Q) > 2) {
    let found = false;
    for (let j = degree(Q); j >= 2; j--) {
      if (degree(Q) / j > 2 || Q.terms.some(([v]) => v[0] % j)) continue;
      const n0 = Math.min(...N.terms.map(([v]) => v[0])),
        d0 = Math.min(...D.terms.map(([v]) => v[0]));
      if (
        !Number.isFinite(n0) ||
        !Number.isFinite(d0) ||
        (n0 - d0 + 1) % j ||
        N.terms.some(([v]) => (v[0] - n0) % j) ||
        D.terms.some(([v]) => (v[0] - d0) % j)
      )
        continue;
      function deflate(p: Poly, offset: number) {
        return new Poly(
          ring,
          p.terms.map(([v, c]) => [[(v[0] - offset) / j, ...v.slice(1)], c]),
        );
      }
      Q = deflate(Q, 0);
      N = deflate(N, n0);
      D = deflate(D, d0).scale([BigInt(j), 1n]);
      const e = (n0 - d0 + 1) / j - 1;
      if (e >= 0) N = N.mul(X.pow(e));
      else D = D.mul(X.pow(-e));
      coordinate = pow("x", j);
      if (e < 0) assumptions.push(nonzero("x"));
      found = true;
      break;
    }
    if (!found) return;
  }
  if (degree(Q) > 2 || !degree(Q) || degree(N) > 32 || degree(D) > 40) return;
  const [c, b, a] = [0, 1, 2].map((j) => polynomialFormula(coefficientX(Q, j)));
  if (a === undefined || b === undefined || c === undefined) return;
  const u = coordinate,
    q = polynomialIn(Q, u),
    disc = sub(pow(b, 2), mul(4, mul(a, c)));
  const fn = (v: F): F => ["Function", v, t];
  function sum(n: F, d: F, at: F): F {
    return ["LaurentPoleSum", fn(n), fn(d), at];
  }
  // X=U/V, sqrt(Q(X))=W/(V scale), dX/dt=J/V². Homogenization
  // keeps the parameter-dependent factors in the submitted expression.
  function chart(U: F, V: F, W: F, J: F, scale: F, at: F): F {
    let n = mul(polynomialIn(N, U, V), mul(W, J)),
      d = polynomialIn(D, U, V);
    const e = degree(D) - degree(N) - 3;
    if (e >= 0) n = mul(n, pow(V, e));
    else d = mul(d, pow(V, -e));
    return div(sum(n, d, at), scale);
  }

  // At infinity use t=sqrt(a Q)-a u. At the ordinate intercept use
  // t=(sqrt(c Q)-c)/u in its form regular at u=0.
  const Vinf = sub(mul(a, b), mul(mul(2, a), t)),
    Uinf = sub(pow(t, 2), mul(a, c));
  const Winf = add(mul(t, Vinf), mul(a, Uinf)),
    Jinf = add(mul(mul(2, t), Vinf), mul(mul(2, a), Uinf));
  const infinity = () =>
    chart(Uinf, Vinf, Winf, Jinf, sqrt(a), sub(sqrt(mul(a, q)), mul(a, u)));
  const V0 = sub(pow(t, 2), mul(a, c)),
    U0 = sub(mul(b, c), mul(mul(2, c), t));
  const W0 = add(mul(c, V0), mul(t, U0)),
    J0 = sub(mul(mul(-2, c), V0), mul(U0, mul(2, t)));
  const origin = () =>
    chart(
      U0,
      V0,
      W0,
      J0,
      sqrt(c),
      div(add(mul(a, u), b), add(1, div(sqrt(q), sqrt(c)))),
    );
  // With two real roots use a line through (h,0): t=y/(u−h).
  const h = div(sub(sqrt(disc), b), mul(2, a)),
    vroot = sub(pow(t, 2), a),
    slope = sqrt(disc),
    uroot = add(mul(h, vroot), slope);
  const root = () =>
    chart(
      uroot,
      vroot,
      mul(t, slope),
      mul(-2, mul(t, slope)),
      1,
      div(sqrt(q), sub(u, h)),
    );
  let value: F;
  if (a === 0) {
    // y itself is the coordinate, u=(t²-c)/b and du/dt=2t/b.
    const U = sub(pow(t, 2), c);
    const moving = chart(U, b, mul(t, b), mul(mul(2, t), b), 1, sqrt(q));
    value = choose(
      ["Equal", b, 0],
      mul(sqrt(c), sum(polynomialIn(N, t), polynomialIn(D, t), u)),
      moving,
    );
  } else {
    let distinct = choose(
      positive(c),
      origin(),
      choose(positive(a), infinity(), root()),
    );
    if (method === "half-angle") {
      const center = div(neg(b), mul(2, a)),
        k = sub(c, div(pow(b, 2), mul(4, a)));
      // Q=k+a(u-center)^2. The same scaled half-angle works for sin
      // when a<0 and sinh when a>0, with its positive ordinate.
      const avt = mul(mul(a, k), pow(t, 2)),
        V = sub(1, avt),
        W = add(1, avt);
      const U = add(mul(center, V), mul(mul(2, k), t)),
        J = mul(mul(2, k), W);
      const at = div(sub(u, center), mul(k, add(1, sqrt(div(q, k)))));
      distinct = choose(
        positive(k),
        chart(U, V, mul(k, W), J, sqrt(k), at),
        distinct,
      );
    }
    // When a vanishes after specialization the origin formula still applies
    // if c>0. The direct linear formula covers every other affine radicand.
    const U = sub(pow(t, 2), c);
    const linear = choose(
      ["Equal", b, 0],
      mul(sqrt(c), sum(polynomialIn(N, t), polynomialIn(D, t), u)),
      chart(U, b, mul(t, b), mul(mul(2, t), b), 1, sqrt(q)),
    );
    const linearRoot = add(mul(2, mul(a, u)), b);
    const tangent = mul(
      div(choose(positive(linearRoot), 1, -1), mul(2, sqrt(a))),
      sum(
        mul(polynomialIn(N, t), add(mul(2, mul(a, t)), b)),
        polynomialIn(D, t),
        u,
      ),
    );
    value = choose(
      ["Equal", a, 0],
      linear,
      choose(["Equal", disc, 0], tangent, distinct),
    );
  }
  return poleStudy(
    value,
    assumptions,
    "rationalize the conic by its intercept, asymptote or real root",
    "The selected Euler coordinate satisfies Y²=Q(X). The homogeneous factors give the original rational multiplier times Y and dX/dt. The regular inverse slope, asymptote or root selects the requested positive determination. The linear and double-root cases have their own primitive.",
    {
      coordinate,
      radicand: polynomialIn(Q, u),
      rationalNumerator: polynomialIn(N, u),
      rationalDenominator: polynomialIn(D, u),
    },
  );
}
