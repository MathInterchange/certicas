// Elementary real charts for nested radicals, half-powers and inverse angles.
import { type Formula as F, numberValue } from "./logarithmic.ts";
import {
  poleSum,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { certificate } from "./chain-products.ts";
import * as Q from "./rational-coordinate.ts";
const x = "x",
  one = Q.constant(1n),
  two = Q.constant(2n),
  t = Q.T;
const pow = (v: F, k: F): F => ["Power", v, k],
  sqrt = (v: F): F => ["Sqrt", v],
  neg = (v: F): F => ["Negate", v];
const pos = (v: F): F => ["Greater", v, 0],
  nz = (v: F): F => ["NotEqual", v, 0];
const fractionPrimitive = ([n, d]: Q.Fraction, z: F) =>
  poleSum(n.map(numberValue), d.map(numberValue), z);
export function chartMatch(template: F, input: F, params: readonly string[]) {
  const values: Record<string, F> = Object.create(null);
  function visit(p: F, f: F): boolean {
    if (typeof p === "string" && p.startsWith("$")) {
      if (
        !(typeof f === "string" && params.includes(f)) &&
        !(typeof f === "number" && Number.isSafeInteger(f))
      )
        return false;
      const name = p.slice(1);
      if (Object.hasOwn(values, name)) return values[name] === f;
      values[name] = f;
      return true;
    }
    if (typeof p !== "object") return p === f;
    return (
      typeof f === "object" &&
      p.length === f.length &&
      p[0] === f[0] &&
      p.slice(1).every((a, i) => visit(a, f[i + 1]))
    );
  }
  return visit(template, input) ? values : undefined;
}

export function regularAlgebraicChart(input: F, params: readonly string[]) {
  const match = (p: F) => chartMatch(p, input, params);
  const x2 = pow(x, 2),
    x4 = pow(x, 4),
    quart = add("$k", x4),
    y = sqrt(add(neg(x2), sqrt(quart)));
  const nested = match(div(1, mul(quart, y)));
  if (nested) {
    const k = nested.k,
      D = add(k, x4),
      Y = sqrt(add(neg(x2), sqrt(D))),
      value = div(["Arctan", div(x, Y)], k);
    const guards: F[] = [
      ["HolomorphicExpression", input, x],
      ["HolomorphicExpression", value, x],
    ];
    if (typeof k !== "number" || k <= 0) guards.push(pos(k));
    return {
      ...certificate(
        value,
        guards,
        "reduce a nested quartic root by an arctangent",
        "Writing y²=sqrt(k+x⁴)−x² gives y²(y²+2x²)=k. Implicit differentiation gives y′=−xy/(y²+x²). Consequently (atan(x/y))′=y(y²+2x²)/(y²+x²)²=k/(y(k+x⁴)) on the regular sheet.",
        { radical: Y, quartic: D },
      ),
      complexVariable: true,
    };
  }
  const ell = add(add(-1, mul(4, x)), mul(4, sqrt(mul(add(-1, x), x))));
  if (match(mul(pow(x, div(3, 2)), ["Ln", ell]))) {
    const z = add(sqrt(x), sqrt(sub(x, 1))),
      sqrtX = Q.quotient(Q.sum(t, Q.quotient(one, t)), two);
    const R = Q.quotient(
      Q.product(Q.constant(4n), Q.product(t, Q.power(sqrtX, 5))),
      Q.sum(one, Q.product(two, Q.power(t, 2))),
    );
    const value = mul(
      div(2, 5),
      sub(mul(pow(x, div(5, 2)), ["Ln", ell]), fractionPrimitive(R, z)),
    );
    return certificate(
      value,
      [
        ["Greater", x, 1],
        ["HolomorphicExpression", value, x],
      ],
      "integrate the logarithm on a rationalized pair of square roots",
      "For t=√x+√(x−1), √x=(t+1/t)/2 and the log argument becomes 1+2t². Integration by parts with primitive (2/5)x^(5/2) leaves the exact rational differential √x⁵·4t/(1+2t²) dt times 2/5. Its Laurent principal parts give the displayed antiderivative.",
      { coordinate: z },
    );
  }
  const D = add("$d", mul("$e", x2)),
    angle: F = ["Arctan", div(mul(x, sqrt(neg("$e"))), sqrt(D))];
  const arc = match(div(angle, x2));
  if (arc) {
    const { d, e } = arc,
      root = sqrt(add(d, mul(e, x2))),
      theta: F = ["Arctan", div(mul(x, sqrt(neg(e))), root)];
    const value = sub(
      neg(div(theta, x)),
      mul(sqrt(div(neg(e), d)), ["Arctanh", div(root, sqrt(d))]),
    );
    return certificate(
      value,
      [pos(d), pos(neg(e)), pos(add(d, mul(e, x2))), nz(x)],
      "integrate an inverse-angle pole by parts",
      "The angle derivative is √(−e)/√(d+ex²). Integrating x⁻² by parts leaves √(−e)/(x√(d+ex²)); the substitution u=√(d+ex²)/√d gives −√(−e/d) atanh(u). The premises ensure 0<u<1.",
      { angle: theta },
    );
  }
  const root = sqrt(add(1, mul("$b", x2))),
    A: F = ["Arccos", root];
  const circular = match(div(pow(A, "$n"), root));
  if (circular) {
    const { b, n } = circular,
      u: F = ["Arccos", sqrt(add(1, mul(b, x2)))];
    const v: F = [
      "Which",
      ["Equal", n, -1],
      ["Ln", u],
      "True",
      div(pow(u, add(n, 1)), add(n, 1)),
    ];
    return certificate(
      div(v, sqrt(neg(b))),
      [pos(neg(b)), pos(x), pos(add(1, mul(b, x2)))],
      "change from a quadratic cosine to its angle",
      "Here cos(u)=√(1+bx²), sin(u)=√(−b)x and dx/cos(u)=du/√(−b). The power rule or logarithm at n=−1 completes the primitive.",
      { angle: u },
    );
  }
  const sum = add(mul("$b", ["Cosh", x]), mul("$c", ["Sinh", x])),
    delta = sqrt(sub(pow("$b", 2), pow("$c", 2)));
  for (const [sign, k] of [
    [1, 5],
    [-1, -3],
  ]) {
    const B = sign === 1 ? add(sum, delta) : sub(sum, delta),
      p = pow(B, div(Math.abs(k), 2)),
      m = match(k < 0 ? div(1, p) : p);
    if (!m) continue;
    const { b, c } = m,
      scale = div(sqrt(sub(pow(b, 2), pow(c, 2))), 2);
    const z = mul(
      ["Exp", div(x, 2)],
      pow(div(add(b, c), sub(b, c)), div(1, 4)),
    );
    const shape = Q.sum(t, Q.quotient(Q.constant(BigInt(sign)), t)),
      R = Q.quotient(Q.product(two, Q.power(shape, k)), t);
    const value = mul(pow(scale, div(k, 2)), fractionPrimitive(R, z)),
      guards: F[] = [["Greater", b, ["Abs", c]]];
    if (sign < 0) guards.push(["Greater", z, 1]);
    guards.push(["HolomorphicExpression", value, x]);
    return certificate(
      value,
      guards,
      "rationalize a repeated hyperbolic binomial",
      "The parameter inequality gives a positive scale A. The powered base equals A(t±1/t)² in the exponential half-angle; the chart fixes its square-root sign. Substitution of dx=2dt/t yields the Laurent reduction.",
      { coordinate: z, scale, integerPower: k },
    );
  }
  const phase: F = ["Arctanh", mul("$a", x)],
    rad = sub("$c", div("$c", mul(pow("$a", 2), x2)));
  for (const [k, n, j] of [
    [3, 5, 0],
    [-2, 1, -2],
  ]) {
    const expr =
        k > 0
          ? mul(["Exp", mul(k, phase)], pow(rad, div(n, 2)))
          : div(sqrt(rad), mul(["Exp", mul(-k, phase)], x2)),
      m = match(expr);
    if (!m) continue;
    const { a, c } = m,
      ax = mul(a, x),
      z: F = ["Exp", ["Arctanh", ax]];
    const t2 = Q.power(t, 2),
      sm = Q.sum(t2, one),
      df = Q.sum(t2, Q.constant(-1n)),
      Y = Q.quotient(df, sm);
    const R = Q.product(
      Q.product(Q.power(t, k), Q.power(Y, j)),
      Q.product(
        Q.power(Q.quotient(Q.product(two, t), df), n),
        Q.quotient(Q.product(Q.constant(4n), t), Q.power(sm, 2)),
      ),
    );
    const value = mul(
      div(pow(sqrt(neg(c)), n), pow(a, j + 1)),
      fractionPrimitive(R, z),
    );
    return certificate(
      value,
      [
        pos(neg(c)),
        nz(a),
        pos(ax),
        ["Less", ax, 1],
        ["HolomorphicExpression", value, x],
      ],
      "rationalize an inverse hyperbolic exponential and its radical",
      "For t=exp(atanh(ax)), ax=(t²−1)/(t²+1), the radical equals 2√(−c)t/(t²−1), and dx=4t dt/(a(1+t²)²). The common chart fixes the signs of both roots. Exact rational arithmetic gives the displayed pole sum.",
      { coordinate: z, exponents: [k, n, j] },
    );
  }
}
