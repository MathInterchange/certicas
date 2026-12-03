import {
  derivative,
  declared,
  type Coordinates,
  read,
  signs,
  Unsupported,
  type Expr,
  type Variable,
} from "./expressions.ts";
import {
  plus,
  times,
  rational,
  format,
  type Rational,
} from "../polynomial-factorization/polynomial.ts";

// Sparse integer polynomials. Atom names are structural and products are commutative.
type Poly = Map<string, bigint>;
type Fraction = readonly [Poly, Poly];
const unit: Poly = new Map([["[]", 1n]]);
const constant = (n: bigint): Fraction => [
  n ? new Map([["[]", n]]) : new Map(),
  unit,
];
const atom = (key: string): Fraction => [
  new Map([[JSON.stringify([key]), 1n]]),
  unit,
];
function accumulate(p: Poly, k: string, n: bigint) {
  const value = (p.get(k) ?? 0n) + n;
  if (value) p.set(k, value);
  else p.delete(k);
  if (p.size > 400 || value.toString(2).length > 4096)
    throw new Unsupported("Algebra budget exceeded");
}
function add(a: Poly, b: Poly, sign = 1n) {
  const result = new Map(a);
  for (const [k, n] of b) accumulate(result, k, sign * n);
  return result;
}
function mul(a: Poly, b: Poly) {
  const result: Poly = new Map();
  if (a.size * b.size > 10000)
    throw new Unsupported("Product exceeds the algebra budget");
  for (const [k, n] of a)
    for (const [l, m] of b) {
      const factors: string[] = [...JSON.parse(k), ...JSON.parse(l)];
      if (factors.length > 128)
        throw new Unsupported("Degree exceeds the algebra budget");
      accumulate(result, JSON.stringify(factors.sort()), n * m);
    }
  return result;
}
function product([a, b]: Fraction, [c, d]: Fraction): Fraction {
  return [mul(a, c), mul(b, d)];
}
function sum([a, b]: Fraction, [c, d]: Fraction, sign = 1n): Fraction {
  return [add(mul(a, d), mul(b, c), sign), mul(b, d)];
}

function normalize(f: Expr, v: Coordinates): Fraction {
  if (typeof f === "number") return constant(BigInt(f));
  if (typeof f === "string") return atom(JSON.stringify(f));
  const [op, a, b] = f;
  if (
    (op === "Sin" || op === "Cos") &&
    typeof a === "object" &&
    a[0] === "Multiply"
  ) {
    const angle = a[1] === 2 ? a[2] : a[2] === 2 ? a[1] : undefined;
    if (declared(angle, v)) {
      const sine = normalize(["Sin", angle], v),
        cosine = normalize(["Cos", angle], v);
      return op === "Sin"
        ? product(constant(2n), product(sine, cosine))
        : sum(product(cosine, cosine), product(sine, sine), -1n);
    }
  }
  if ((op === "Sin" || op === "Cos") && declared(a, v)) {
    // The rational parametrization covers a dense subset of the unit circle.
    // Only identities of everywhere-defined continuous expressions are endorsed.
    const z = atom("@circle:" + a),
      z2 = product(z, z);
    return [
      op === "Sin"
        ? product(constant(2n), z)[0]
        : sum(constant(1n), z2, -1n)[0],
      sum(constant(1n), z2)[0],
    ];
  }
  if (["Sin", "Cos", "Arctan", "Exp"].includes(op))
    return atom(JSON.stringify(f));
  const x = normalize(a, v);
  if (op === "Negate") return product(constant(-1n), x);
  if (op === "Power") {
    let y = constant(1n);
    for (let i = 0; i < Number(b); i++) y = product(y, x);
    return y;
  }
  const y = normalize(b, v);
  if (op === "Add" || op === "Subtract")
    return sum(x, y, op === "Add" ? 1n : -1n);
  return op === "Multiply" ? product(x, y) : product(x, [y[1], y[0]]);
}

type Range = readonly [Rational, Rational];
const point = (n: number): Range => [rational(BigInt(n)), rational(BigInt(n))];
function compare(a: Rational, b: Rational) {
  const d = a[0] * b[1] - b[0] * a[1];
  return d < 0n ? -1 : d > 0n ? 1 : 0;
}
function rangeProduct(a: Range, b: Range): Range {
  const vs = [
    times(a[0], b[0]),
    times(a[0], b[1]),
    times(a[1], b[0]),
    times(a[1], b[1]),
  ].sort(compare);
  if (vs.some(([n, d]) => n.toString(2).length + d.toString(2).length > 8192))
    throw new Unsupported("Witness budget exceeded");
  return [vs[0], vs[3]];
}
function negate(a: Rational): Rational {
  return [-a[0], a[1]];
}

// Exact enclosures at small rational witnesses. Taylor's alternating bounds give
// 5/6 ≤ sin(1) ≤ 1 and 1/2 ≤ cos(1) ≤ 13/24, also usable by parity at -1.
export function enclosure(f: Expr, at: Record<string, number>): Range | undefined {
  if (typeof f === "number") return point(f);
  if (typeof f === "string") return point(at[f]);
  const [op, a, b] = f;
  const left = enclosure(a, at);
  if (!left) return;
  if (op === "Negate") return [negate(left[1]), negate(left[0])];
  if (["Sin", "Cos", "Exp", "Arctan"].includes(op)) {
    if (compare(left[0], left[1]) !== 0) return;
    const [n, d] = left[0];
    if (n === 0n) return point(op === "Cos" || op === "Exp" ? 1 : 0);
    if (d === 1n && (n === 1n || n === -1n)) {
      if (op === "Cos") return [rational(1n, 2n), rational(13n, 24n)];
      if (op === "Sin")
        return n === 1n
          ? [rational(5n, 6n), rational(1n)]
          : [rational(-1n), rational(-5n, 6n)];
    }
    return;
  }
  if (op === "Power") {
    let y = point(1);
    for (let i = 0; i < Number(b); i++) y = rangeProduct(y, left);
    return y;
  }
  const right = enclosure(b, at);
  if (!right) return;
  if (op === "Add") return [plus(left[0], right[0]), plus(left[1], right[1])];
  if (op === "Subtract")
    return [plus(left[0], negate(right[1])), plus(left[1], negate(right[0]))];
  if (op === "Multiply") return rangeProduct(left, right);
  if (right[0][0] * right[1][0] <= 0n) return;
  return rangeProduct(left, [
    rational(right[1][1], right[1][0]),
    rational(right[0][1], right[0][0]),
  ]);
}

function* witnesses(coordinates: Coordinates) {
  const axes = typeof coordinates === "string" ? [coordinates] : coordinates;
  const origin = Object.fromEntries([...axes, "C"].map((axis) => [axis, 0]));
  yield origin;
  for (const axis of axes)
    for (const value of [1, -1]) yield { ...origin, [axis]: value };
  if (axes.length > 1)
    yield Object.fromEntries([...axes.map((axis) => [axis, 1]), ["C", 0]]);
  yield { ...origin, C: 1 };
  yield Object.fromEntries([...axes, "C"].map((axis) => [axis, 1]));
}

export function checkEqual(before: Expr, after: Expr, v: Coordinates) {
  try {
    before = read(before, v);
    after = read(after, v);
    signs(before);
    signs(after);
    const residual = sum(normalize(before, v), normalize(after, v), -1n);
    if (residual[1].size && !residual[0].size)
      return { status: "proven" as const, reason: "exact_identity" };
    for (const at of witnesses(v)) {
      const a = enclosure(before, at),
        b = enclosure(after, at);
      if (a && b && (compare(a[1], b[0]) < 0 || compare(b[1], a[0]) < 0))
        return {
          status: "refuted" as const,
          reason: "disjoint_exact_enclosures",
          point: at,
          before: a.map(format),
          after: b.map(format),
        };
    }
    return { status: "unchecked" as const, reason: "Identity not established" };
  } catch (e) {
    if (!(e instanceof Unsupported)) throw e;
    return { status: "unchecked" as const, reason: e.message };
  }
}

export function checkPrimitive(
  integrand: Expr,
  candidate: unknown,
  v: Variable,
) {
  try {
    const f = read(candidate, v);
    signs(f);
    return checkEqual(integrand, derivative(f, v), v);
  } catch (e) {
    if (!(e instanceof Unsupported)) throw e;
    return { status: "unchecked" as const, reason: e.message };
  }
}
