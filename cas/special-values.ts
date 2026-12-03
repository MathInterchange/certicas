import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  one,
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  v: unknown,
  head: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === head && v.length === n + 1;
const open = (id: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted value leaves the exact special-function identity open.",
  open: [id],
});
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Divide", a, b];
const pow = (a: Formula, b: number): Formula => ["Power", a, b];
function fraction(f: Formula) {
  if (!node(f, "Divide", 2)) return;
  const [, n, d] = f;
  if (
    typeof n === "number" &&
    Number.isSafeInteger(n) &&
    typeof d === "number" &&
    Number.isSafeInteger(d) &&
    d !== 0
  )
    return rational(BigInt(n), BigInt(d));
}
// Gamma(f+k) = multiplier * Gamma(f), with 0 < f < 1.
function gammaArgument(f: Formula) {
  if (!node(f, "Gamma", 1)) return;
  const q = fraction(f[1]);
  if (!q) return;
  const [n, d] = q,
    a = ((n % d) + d) % d;
  if (a === 0n) return;
  const k = (n - a) / d;
  if (k > 128n || k < -128n) return;
  let multiplier = one;
  for (let j = 0n; j < k; j++)
    multiplier = times(multiplier, rational(a + j * d, d));
  for (let j = k; j < 0n; j++)
    multiplier = times(multiplier, rational(d, a + j * d));
  return { a, d, k, multiplier };
}
function gammaProduct(f: Formula) {
  if (!node(f, "Multiply", 2)) return;
  const a = gammaArgument(f[1]),
    b = gammaArgument(f[2]);
  if (!a || !b || a.d !== b.d || a.a + b.a !== a.d) return;
  const q = rational(a.a < b.a ? a.a : b.a, a.d),
    coeff = times(a.multiplier, b.multiplier);
  const angle = mul(numberValue(q), "Pi"),
    sine: Formula = ["Sin", angle];
  const simple = q[0] === 1n && [2n, 3n, 4n, 6n].includes(q[1]);
  const radicand = q[1] === 3n ? 3 : 2,
    root: Formula = ["Sqrt", radicand];
  const radical = simple && (q[1] === 3n || q[1] === 4n);
  const sineDen = simple && q[1] !== 2n ? 2 : 1;
  const value = simple
    ? mul(
        numberValue(
          times(
            coeff,
            rational(BigInt(sineDen), radical ? BigInt(radicand) : 1n),
          ),
        ),
        mul(radical ? root : 1, "Pi"),
      )
    : div(mul(numberValue(coeff), "Pi"), sine);
  const R = new SparseRing(["Pi", "Root", "Sine"], "lex");
  const atoms = new Map<string, Formula>([
    [JSON.stringify("Pi"), "Pi"],
    [JSON.stringify(root), "Root"],
    [
      JSON.stringify(sine),
      simple ? div(radical ? "Root" : 1, sineDen) : "Sine",
    ],
  ]);
  const read = (v: Formula) => expand(R, renameAtoms(v, atoms));
  const reduce = (p: SparsePolynomial) =>
    new SparsePolynomial(
      R,
      p.terms.map(([[j, k, t], c]) => [
        [j, k % 2, t],
        times(c, [BigInt(radicand) ** BigInt(Math.floor(k / 2)), 1n]),
      ]),
    );
  const S = read(sine)!,
    pi = R.generator("Pi").scale(coeff);
  function assess(v: Formula): Verdict {
    const p = translate(v),
      quotient = node(p, "Divide", 2);
    const n = read(quotient ? p[1] : p),
      d = read(quotient ? p[2] : 1);
    // Every generator here is strictly positive. A nonzero monomial denominator
    // can be cleared before reducing the candidate modulo Root² = radicand.
    if (!n || !d || d.terms.length !== 1)
      return open("reflection_product_and_denominator");
    try {
      if (!reduce(n.mul(S)).equals(reduce(pi.mul(d))))
        return open("reflection_product");
    } catch (e) {
      if (e instanceof RangeError) return open("polynomial_budget");
      throw e;
    }
    return {
      status: "proven",
      reason:
        "Gamma recurrence shifts both rational arguments to complementary fractions in (0,1). Euler reflection fixes their product. Multiplication by the strictly positive sine and the candidate denominator gives zero residual in exact arithmetic.",
      artifact: {
        identity: "Gamma(z) Gamma(1-z) sin(pi z) = pi",
        fraction: numberValue(q),
        shifts: [Number(a!.k), Number(b!.k)],
        recurrenceMultiplier: numberValue(coeff),
        positiveSine: true,
        reference: "https://dlmf.nist.gov/5.5",
      },
    };
  }
  return { value, assess };
}
function halfPolylog(f: Formula) {
  if (!node(f, "PolyLog", 2) || (f[1] !== 2 && f[1] !== 3)) return;
  const q = fraction(f[2]);
  if (!q || q[0] !== 1n || q[1] !== 2n) return;
  const order = f[1],
    log: Formula = ["Ln", 2],
    zeta: Formula = ["Zeta", 3],
    pi2 = pow("Pi", 2);
  const value: Formula =
    order === 2
      ? ["Subtract", div(pi2, 12), div(pow(log, 2), 2)]
      : [
          "Add",
          ["Subtract", div(mul(7, zeta), 8), div(mul(pi2, log), 12)],
          div(pow(log, 3), 6),
        ];
  const R = new SparseRing(["Pi", "Log2", "Zeta3"], "lex");
  const atoms = new Map<string, Formula>([
    [JSON.stringify("Pi"), "Pi"],
    [JSON.stringify(log), "Log2"],
    [JSON.stringify(zeta), "Zeta3"],
    [JSON.stringify(["Zeta", 2]), div(pow("Pi", 2), 6)],
  ]);
  const piSquared = R.generator("Pi").pow(2),
    l = R.generator("Log2"),
    z = R.generator("Zeta3");
  function assess(v: Formula): Verdict {
    const c = expand(R, renameAtoms(translate(v), atoms));
    if (!c) return open("exact_polylogarithm_value");
    // In the trilogarithm identity the third argument is -1. Splitting its
    // absolutely convergent series into even and odd terms gives -3 ζ(3)/4.
    const lhs =
      order === 2
        ? c.scale([2n, 1n])
        : c.scale([2n, 1n]).sub(z.scale([3n, 4n]));
    const rhs =
      order === 2
        ? piSquared.scale([1n, 6n]).sub(l.pow(2))
        : z.sub(piSquared.mul(l).scale([1n, 6n])).add(l.pow(3).scale([1n, 3n]));
    if (!lhs.equals(rhs)) return open("polylogarithm_functional_equation");
    return {
      status: "proven",
      reason:
        order === 2
          ? "At one half, Euler reflection relates twice the submitted value to ζ(2) minus log²(2). Exact polynomial comparison gives zero residual."
          : "At one half, the real trilogarithm reflection identity relates twice the submitted value plus Li₃(−1) to ζ(3) − ζ(2) log(2) + log³(2)/3. Even and odd terms give Li₃(−1) = −3ζ(3)/4. Exact polynomial comparison gives zero residual.",
      artifact: {
        order,
        argument: [1, 2],
        branch: "real power series",
        identity:
          order === 2
            ? "Euler dilogarithm reflection"
            : "trilogarithm three-term identity",
        residual: 0,
      },
    };
  }
  return { value, assess };
}
export function specialValues(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "requiredForm", "premises", "domains"].includes(k),
    ) ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.domains !== undefined && JSON.stringify(source.domains) !== "{}") ||
    (source.requiredForm !== undefined &&
      source.requiredForm !== "exact special value")
  )
    return;
  const cmd = translate(source.command);
  if (node(cmd, "Simplify", 1))
    return gammaProduct(cmd[1]) ?? halfPolylog(cmd[1]);
}
