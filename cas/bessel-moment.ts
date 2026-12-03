import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { scalar } from "./local-limits.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import {
  times,
  rational,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  typeof f === "object" && Array.isArray(f) && f[0] === h && f.length === n + 1;
const X = new SparseRing(["x"], "lex");
function monomial(f: Formula) {
  const p = expand(X, f);
  if (p?.terms.length === 1) {
    const [[[k], c]] = p.terms;
    return { k, c };
  }
}
function factors(f: Formula): Formula[] {
  return node(f, "Multiply", 2) ? [...factors(f[1]), ...factors(f[2])] : [f];
}
function split(f: Formula, head: string, arity: number) {
  const parts = factors(f),
    i = parts.findIndex((v) => node(v, head, arity));
  if (i < 0) return;
  const atom = parts[i];
  if (!node(atom, head, arity)) return;
  const term = monomial(
    parts
      .filter((_, j) => j !== i)
      .reduce<Formula>((p, v) => ["Multiply", p, v], 1),
  );
  if (term) return { ...term, atom };
}
export function besselMoment(input: Formula) {
  const source = split(input, "BesselJ", 2);
  if (!source) return;
  const order = source.atom[1],
    arg = monomial(source.atom[2]);
  if (
    typeof order !== "number" ||
    !Number.isInteger(order) ||
    order < 0 ||
    order > 20 ||
    arg?.k !== 1 ||
    source.k > 32
  )
    return;
  const n = order,
    N = source.k + n + 1,
    lambda = arg.c;
  let lead = source.c;
  for (let j = 1; j <= n; j++)
    lead = times(lead, times(lambda, rational(1n, BigInt(2 * j))));
  const h = times(times(lambda, lambda), [-1n, 4n]);
  const index = numberValue(rational(BigInt(N), 2n));
  const value: Formula = [
    "Multiply",
    [
      "Multiply",
      numberValue(times(lead, rational(1n, BigInt(N)))),
      ["Power", "x", N],
    ],
    [
      "Hypergeometric1F2",
      index,
      n + 1,
      numberValue(rational(BigInt(N + 2), 2n)),
      ["Multiply", numberValue(h), ["Power", "x", 2]],
    ],
  ];
  function assess(raw: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted entire series needs the correct leading term and coefficient recurrence at all orders.",
      open: ["bessel_moment_series"],
    };
    let v = raw;
    if (node(v, "Add", 2)) {
      if (scalar(v[1])) v = v[2];
      else if (scalar(v[2])) v = v[1];
    }
    const part = split(v, "Hypergeometric1F2", 4);
    if (
      !part ||
      part.k !== N ||
      format(times(part.c, [BigInt(N), 1n])) !== format(lead)
    )
      return open;
    const a = scalar(part.atom[1]),
      b = scalar(part.atom[2]),
      c = scalar(part.atom[3]),
      phase = monomial(part.atom[4]);
    if (!a || !b || !c || b[0] <= 0n || c[0] <= 0n || phase?.k !== 2)
      return open;
    const R = new SparseRing(["j"], "lex"),
      j = R.generator("j"),
      aff = (s: Rational) => j.add(R.constant(format(s)));
    const exponent = j.scale([2n, 1n]).add(R.constant(N));
    const lhs = exponent
      .add(R.constant(2))
      .mul(aff(a))
      .mul(j.add(R.constant(n + 1)))
      .scale(phase.c);
    const rhs = exponent.mul(aff(b)).mul(aff(c)).scale(h);
    if (!lhs.equals(rhs)) return open;
    return {
      status: "proven",
      reason:
        "The leading coefficient and the rational ratio of successive differentiated terms agree identically with the Bessel series. The lower parameters are positive and the factorial denominators give entire series, so termwise differentiation is valid on the real line.",
      artifact: {
        besselOrder: n,
        power: source!.k,
        scale: format(lambda),
        leading: format(lead),
        coefficientIdentity: lhs.toJSON(),
        domain: "R",
      },
    };
  }
  return {
    method: "integrate the entire Bessel series term by term",
    value: () => value,
    assess,
    premises: [],
  };
}
