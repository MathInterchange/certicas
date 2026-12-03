// Outward-rounded binary64 enclosures on real regular charts.
export type Interval = readonly [number, number];
const bits = new DataView(new ArrayBuffer(8));
function up(x: number): number {
  if (x === Infinity) return x;
  if (x === 0) return Number.MIN_VALUE;
  bits.setFloat64(0, x);
  bits.setBigUint64(0, bits.getBigUint64(0) + (x > 0 ? 1n : -1n));
  return bits.getFloat64(0);
}
const down = (x: number) => -up(-x);
function box(a: number, b = a): Interval {
  if (!Number.isFinite(a) || !Number.isFinite(b) || a > b)
    throw RangeError("Expected finite ordered interval");
  return [a, b];
}
const add = (a: Interval, b: Interval) =>
  box(down(a[0] + b[0]), up(a[1] + b[1]));
const neg = (a: Interval) => box(-a[1], -a[0]);
function mul(a: Interval, b: Interval) {
  const p = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]];
  return box(down(Math.min(...p)), up(Math.max(...p)));
}
function inv(a: Interval) {
  if (a[0] <= 0 && a[1] >= 0) throw RangeError("Interval contains a pole");
  return box(down(1 / a[1]), up(1 / a[0]));
}
function power(a: Interval, n: number) {
  let r = box(1);
  for (let i = 0; i < n; ++i) r = mul(r, a);
  return r;
}
function root(a: Interval) {
  if (a[0] <= 0) throw RangeError("Square root outside positive chart");
  function endpoint(x: number, lower: boolean) {
    // Scale by an even power of two so that the verification squares are
    // normal, finite binary64 numbers even at the ends of the exponent range.
    const shift = x < 2 ** -500 ? 512 : x > 2 ** 500 ? -512 : 0;
    const scaled = x * 2 ** shift;
    let y = Math.sqrt(scaled);
    if (lower) while (up(y * y) > scaled) y = down(y);
    else while (down(y * y) < scaled) y = up(y);
    return y * 2 ** (-shift / 2);
  }
  return box(endpoint(a[0], true), endpoint(a[1], false));
}
function sine(a: Interval) {
  let term = a,
    sum = a;
  const z = mul(neg(a), a);
  for (let j = 1; j <= 10; ++j) {
    term = mul(mul(term, z), inv(box(2 * j * (2 * j + 1))));
    sum = add(sum, term);
  }
  // On [-1,1] the omitted Taylor terms have magnitude at most 1/23! < 1e-21.
  return add(sum, box(-1e-21, 1e-21));
}
function elliptic(phi: Interval, m: Interval, first: boolean) {
  if (Math.max(-phi[0], phi[1]) > 1 || Math.max(-m[0], m[1]) > 4)
    throw RangeError(
      "Use |amplitude| ≤ 1 and |parameter| ≤ 4 on a regular chart",
    );
  let sum = box(0);
  const panels = 256;
  for (let j = 0; j < panels; ++j) {
    const s = sine(mul(phi, box(j / panels, (j + 1) / panels))),
      d = root(add(box(1), neg(mul(m, mul(s, s)))));
    sum = add(sum, first ? inv(d) : d);
  }
  return mul(phi, mul(sum, box(1 / panels)));
}
function hypergeometric(a: Interval[], b: Interval[], z: Interval) {
  if (
    a.length > 8 ||
    b.length > 8 ||
    a.length > b.length + 1 ||
    b.some((q) => q[0] <= 0)
  )
    throw RangeError("Outside convergent parameter chart");
  const absZ = Math.max(-z[0], z[1]);
  let term = box(1),
    sum = term;
  for (let k = 0; k < 512; ++k) {
    let ratio = mul(z, inv(box(k + 1)));
    for (const s of a) ratio = mul(ratio, add(s, box(k)));
    for (const s of b) ratio = mul(ratio, inv(add(s, box(k))));
    term = mul(term, ratio);
    sum = add(sum, term);
    const K = k + 1;
    let bound = mul(box(absZ), inv(power(box(K), b.length + 1 - a.length)));
    for (const s of a)
      bound = mul(
        bound,
        add(box(1), mul(box(Math.max(-s[0], s[1])), inv(box(K)))),
      );
    if (bound[1] < 1) {
      const tail = mul(
        box(Math.max(-term[0], term[1])),
        mul(bound, inv(add(box(1), neg(bound)))),
      )[1];
      if (tail < 1e-14) return add(sum, box(-tail, tail));
    }
  }
  throw RangeError("Series tail exceeds enclosure budget");
}
function polygamma(order: number, x: Interval) {
  if (!Number.isSafeInteger(order) || order < 1 || order > 32 || x[0] <= 0)
    throw RangeError("Expected order 1 through 32 and a positive argument");
  const n = 256;
  let sum = box(0),
    factor = box(order % 2 ? 1 : -1);
  for (let j = 1; j <= order; ++j) factor = mul(factor, box(j));
  for (let k = 0; k < n; ++k)
    sum = add(sum, inv(power(add(x, box(k)), order + 1)));
  const at = add(x, box(n)),
    integral = inv(mul(box(order), power(at, order)));
  const tail = box(integral[0], add(integral, inv(power(at, order + 1)))[1]);
  return mul(factor, add(sum, tail));
}
export type SpecialIntervalRequest =
  | { head: "LogarithmicIntegral"; argument: Interval }
  | {
      head: "EllipticF" | "EllipticE";
      amplitude: Interval;
      parameter: Interval;
    }
  | { head: "Polygamma"; order: number; argument: Interval }
  | {
      head: "HypergeometricPFQ";
      numerator: Interval[];
      denominator: Interval[];
      argument: Interval;
    };
export function encloseSpecial(request: SpecialIntervalRequest): Interval {
  const check = (a: Interval) => {
    if (!Array.isArray(a) || a.length !== 2)
      throw RangeError("Expected endpoint pair");
    return box(a[0], a[1]);
  };
  if (request.head === "LogarithmicIntegral")
    return logarithmicIntegralBox(check(request.argument));
  if (request.head === "Polygamma")
    return polygamma(request.order, check(request.argument));
  if (request.head === "HypergeometricPFQ")
    return hypergeometric(
      request.numerator.map(check),
      request.denominator.map(check),
      check(request.argument),
    );
  if (request.head === "EllipticF" || request.head === "EllipticE")
    return elliptic(
      check(request.amplitude),
      check(request.parameter),
      request.head === "EllipticF",
    );
  throw RangeError("Unsupported interval request");
}

// For positive x, reduce x to 2^e y with 1 <= y <= 2. On this
// range log(y)=2 atanh((y-1)/(y+1)), with |(y-1)/(y+1)| <= 1/3.
function logUnit(y: number) {
  const z = mul(add(box(y), box(-1)), inv(add(box(y), box(1))));
  const z2 = mul(z, z);
  let term = z,
    sum = z;
  for (let k = 1; k <= 24; k++) {
    term = mul(term, z2);
    sum = add(sum, mul(term, inv(box(2 * k + 1))));
  }
  // 2*(1/3)^51/(51*(1-1/9)) < 1e-25.
  return add(mul(box(2), sum), box(-1e-25, 1e-25));
}
function realLog(a: Interval) {
  if (a[0] <= 0) throw RangeError("Logarithm meets its cut");
  const log2 = logUnit(2);
  function point(y: number) {
    let n = 0;
    while (y < 1) {
      y *= 2;
      n--;
    }
    while (y > 2) {
      y /= 2;
      n++;
    }
    return add(logUnit(y), mul(box(n), log2));
  }
  return box(point(a[0])[0], point(a[1])[1]);
}
// Ei(w) on the real component, w=log(x). Bound the omitted Taylor
// terms by their first absolute geometric majorant.
function logarithmicIntegralBox(x: Interval): Interval {
  const w = realLog(x);
  if (w[0] <= 0 && w[1] >= 0)
    throw RangeError("li interval contains or cannot separate x=1");
  const M = Math.max(-w[0], w[1]);
  if (M > 32) throw RangeError("li series exceeds the binary64 chart");
  const gamma = box(0.5772156649015327, 0.577215664901533);
  let term = w,
    s = add(gamma, realLog(w[1] < 0 ? neg(w) : w));
  for (let k = 1; k <= 256; k++) {
    s = add(s, mul(term, inv(box(k))));
    const ratio = mul(box(M), inv(box(k + 1)));
    term = mul(mul(term, w), inv(box(k + 1)));
    if (ratio[1] < 1) {
      const tail = mul(
        box(Math.max(-term[0], term[1])),
        inv(mul(box(k + 1), add(box(1), neg(ratio)))),
      )[1];
      if (tail < 1e-16) return add(s, box(-tail, tail));
    }
  }
  throw RangeError("li series did not enclose the tail in budget");
}
type Formula = number | string | readonly [string, ...Formula[]];
/** Enclose a finite root sum on a real chart. Brackets are untrusted hints. */
export function encloseRootSum(
  expression: Formula,
  brackets: readonly Interval[],
  variables: Readonly<Record<string, Interval>> = {},
): Interval {
  if (
    typeof expression !== "object" ||
    expression[0] !== "RootSum" ||
    expression.length !== 3
  )
    throw TypeError("Expected RootSum(polynomial, function)");
  const [, polynomial, fn] = expression;
  if (
    typeof polynomial !== "object" ||
    polynomial[0] !== "List" ||
    polynomial.length < 3 ||
    polynomial.length > 18 ||
    typeof fn !== "object" ||
    fn[0] !== "Function" ||
    fn.length !== 3 ||
    typeof fn[2] !== "string"
  )
    throw TypeError("Expected ascending coefficients and a bound summand");
  function evaluate(f: Formula, env: ReadonlyMap<string, Interval>): Interval {
    if (typeof f === "number" && Number.isSafeInteger(f)) return box(f);
    if (typeof f === "string" && env.has(f)) return env.get(f)!;
    if (typeof f !== "object")
      throw TypeError("Expected an exact scalar or declared variable");
    const [op, u, v] = f;
    if (f.length === 2) {
      const t = evaluate(u, env);
      if (op === "Ln") return realLog(t);
      if (op === "Sqrt") return root(t);
      if (op === "Negate") return neg(t);
    }
    if (f.length === 3) {
      const a = evaluate(u, env);
      if (
        op === "Power" &&
        typeof v === "number" &&
        Number.isSafeInteger(v) &&
        Math.abs(v) <= 64
      )
        return v < 0 ? inv(power(a, -v)) : power(a, v);
      const b = evaluate(v, env);
      if (op === "Add") return add(a, b);
      if (op === "Subtract") return add(a, neg(b));
      if (op === "Multiply") return mul(a, b);
      if (op === "Divide" || op === "Rational") return mul(a, inv(b));
    }
    throw RangeError("Unsupported root sum expression");
  }
  const exact = new Map<string, Interval>();
  const coeffs = polynomial.slice(1).map((c) => evaluate(c, exact));
  const sign = (t: Interval) => (t[0] > 0 ? 1 : t[1] < 0 ? -1 : 0);
  if (!sign(coeffs.at(-1)!) || brackets.length !== coeffs.length - 1)
    throw RangeError(
      "One disjoint sign-changing bracket per polynomial degree is required",
    );
  const env = new Map(
    Object.entries(variables).map(([v, b]) => [v, box(b[0], b[1])]),
  );
  const at = (x: number) =>
    coeffs.reduceRight((s, c) => add(mul(s, box(x)), c), box(0));
  let sum = box(0),
    previous = -Infinity;
  for (const bracket of brackets) {
    let [l, r] = box(bracket[0], bracket[1]);
    const sl = sign(at(l)),
      sr = sign(at(r));
    if (l <= previous || sl * sr !== -1)
      throw RangeError("Brackets must be ordered, disjoint and change sign");
    previous = r;
    // The degree count proves one simple real root per bracket, including
    // when the midpoint's sign is indeterminate at binary64 precision.
    for (let i = 0; i < 64; i++) {
      const m = l / 2 + r / 2;
      if (m <= l || m >= r) break;
      const sm = sign(at(m));
      if (!sm) break;
      if (sm === sl) l = m;
      else r = m;
    }
    env.set(fn[2], box(l, r));
    sum = add(sum, evaluate(fn[1], env));
  }
  return sum;
}
