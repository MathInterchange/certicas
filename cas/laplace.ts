// Unilateral forward transforms on their open half-plane of convergence.
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { literal, type Formula } from "./logarithmic.ts";
import {
  rational,
  times,
  plus,
  format,
  one,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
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
const factors = (f: Formula): Formula[] =>
  node(f, "Multiply", 2) ? [...factors(f[1]), ...factors(f[2])] : [f];
const open = (id: string): Verdict => ({
  status: "unchecked",
  open: [id],
  reason:
    "The submitted transform has an open convergence or value obligation.",
});
function rate(f: Formula, K: SparseRing) {
  const p = expand(K, f);
  if (!p || p.terms.some(([[j]]) => j !== 1)) return;
  return p.terms[0]?.[1] ?? zero;
}
function greater(a: Rational, b: Rational) {
  return a[0] * b[1] > b[0] * a[1];
}
function constant(f: Formula) {
  if (typeof f === "number" && Number.isSafeInteger(f))
    return rational(BigInt(f));
  if (
    node(f, "Divide", 2) &&
    typeof f[1] === "number" &&
    typeof f[2] === "number" &&
    Number.isSafeInteger(f[1]) &&
    Number.isSafeInteger(f[2]) &&
    f[2] !== 0
  )
    return rational(BigInt(f[1]), BigInt(f[2]));
}
// Numerator on the common denominator pole^n. The time polynomial has degree < n.
export function momentNumerator(
  P: SparsePolynomial,
  z: SparsePolynomial,
  b: Rational,
  kind: string,
  pole: SparsePolynomial,
  n: number,
) {
  const S = z.ring;
  let num = S.constant(0);
  let re = S.constant(1),
    im = S.constant(0),
    factorial = 1n;
  for (let j = 0; j < n; j++) {
    const rr = re.mul(z).sub(im.scale(b));
    im = im.mul(z).add(re.scale(b));
    re = rr;
    if (j > 0) factorial *= BigInt(j);
    const c = P.terms.find(([[e]]) => e === j)?.[1];
    if (!c) continue;
    const moment = kind === "Exp" ? S.constant(1) : kind === "Sin" ? im : re;
    num = num.add(
      moment.mul(pole.pow(n - j - 1)).scale(times(c, [factorial, 1n])),
    );
  }
  return num;
}

export function forwardLaplace(source: Record<string, unknown>) {
  const command = source.command;
  let input: Formula, t: unknown, s: unknown;
  if (node(command, "LaplaceTransform", 3) && source.problem === undefined) {
    [, input, t, s] = command;
  } else {
    const p = source.problem as Record<string, unknown> | undefined;
    if (
      !p ||
      p.operation !== "laplace_transform" ||
      Object.keys(p).some(
        (k) => !["operation", "input", "timeVariable", "frequency"].includes(k),
      )
    )
      return;
    t = p.timeVariable;
    s = p.frequency;
    input = p.input as Formula;
    if (
      !node(command, "Integrate", 2) ||
      !same(command[2], ["Tuple", t, 0, "PositiveInfinity"]) ||
      !same(command[1], [
        "Multiply",
        ["Exp", ["Negate", ["Multiply", s, t]]],
        input,
      ])
    )
      return;
  }
  if (
    typeof s !== "string" ||
    typeof t !== "string" ||
    s === t ||
    ![s, t].every((n) => /^[a-z][a-z0-9]*$/.test(n))
  )
    return;
  if (
    Object.keys(source).some(
      (k) =>
        !["command", "problem", "domains", "premises", "convention"].includes(
          k,
        ),
    ) ||
    (source.convention !== undefined && source.convention !== "unilateral")
  )
    return;
  const domains = source.domains as Record<string, string> | undefined;
  if (
    domains !== undefined &&
    (!domains ||
      typeof domains !== "object" ||
      Array.isArray(domains) ||
      Object.entries(domains).some(
        ([n, d]) =>
          !(
            (n === s && (d === "complex" || d === "real")) ||
            (n === t && d === "real")
          ),
      ))
  )
    return;
  const T = new SparseRing([t], "lex"),
    S = new SparseRing([s], "lex");
  let P = T.constant(1),
    a = zero,
    kind = "Exp",
    b = zero;
  for (const factor of factors(translate(input))) {
    if (node(factor, "Exp", 1)) {
      const k = rate(factor[1], T);
      if (!k) return;
      a = plus(a, k);
    } else if (
      node(factor, "Sin", 1) ||
      node(factor, "Cos", 1) ||
      node(factor, "SinIntegral", 1)
    ) {
      if (kind !== "Exp") return;
      const k = rate(factor[1], T);
      if (!k || !k[0]) return;
      b = k;
      kind = factor[0];
    } else {
      const q = expand(T, factor);
      if (!q) return;
      P = P.mul(q);
      if ((P.terms[0]?.[0][0] ?? 0) > 12) return;
    }
  }
  if (!P.terms.length || (kind === "SinIntegral" && P.terms[0][0][0] !== 0))
    return;
  const shift = literal(a),
    freq = literal(b);
  if (shift === undefined || freq === undefined) return;
  const z = S.generator(s).sub(S.constant(format(a)));
  const Z: Formula = shift === 0 ? s : ["Subtract", s, shift];
  const roc: Formula = ["Greater", ["Real", s], shift];
  let used: string | undefined;
  const premises = source.premises;
  if (premises !== undefined && !Array.isArray(premises)) return;
  for (const [i, p] of (premises ?? []).entries()) {
    if (
      !(node(p, "Greater", 2) || node(p, "GreaterEqual", 2)) ||
      !(same(p[1], ["Real", s]) || (domains?.[s] === "real" && p[1] === s))
    )
      return;
    const bound = constant(translate(p[2]));
    if (!bound) return;
    if (
      !used &&
      (greater(bound, a) || (p[0] === "Greater" && format(bound) === format(a)))
    )
      used = "premise-" + (i + 1);
  }

  const n = P.terms[0][0][0] + 1;
  const pole =
    kind === "Exp" ? z : z.pow(2).add(S.constant(format(times(b, b))));
  const den = pole.pow(n);
  let num = S.constant(0);
  let bare: Formula;
  if (kind === "SinIntegral") {
    const C = literal(P.terms[0][1]);
    if (C === undefined) return;
    bare = ["Divide", mul(C, ["Arctan", ["Divide", freq, Z]]), Z];
  } else {
    num = momentNumerator(P, z, b, kind, pole, n);
    const numerator = polynomialFormula(num),
      denominator = polynomialFormula(den);
    if (numerator === undefined || denominator === undefined) return;
    bare = ["Divide", numerator, denominator];
  }
  const value = used ? bare : ["ConditionalExpression", bare, roc];
  function assess(submitted: Formula): Verdict {
    let v = translate(submitted);
    const conditional = node(v, "ConditionalExpression", 2);
    if (conditional) {
      if (!same(v[2], roc)) return open("laplace_half_plane");
      v = v[1];
    } else if (!used) return open("laplace_half_plane");
    if (kind === "SinIntegral") {
      // (1/z) atan(b/z) from integrating the sine frequency from 0 to b.
      if (!node(v, "Divide", 2) || !expand(S, v[2])?.equals(z))
        return open("sine_integral_transform");
      const amp = P.terms[0][1],
        scale = literal(amp);
      const angle =
        scale === 1
          ? v[1]
          : node(v[1], "Multiply", 2) && same(v[1][1], scale)
            ? v[1][2]
            : undefined;
      if (
        !node(angle, "Arctan", 1) ||
        !node(angle[1], "Divide", 2) ||
        !expand(S, angle[1][1])?.equals(S.constant(format(b))) ||
        !expand(S, angle[1][2])?.equals(z)
      )
        return open("sine_integral_frequency");
    } else {
      const N = node(v, "Divide", 2) ? expand(S, v[1]) : expand(S, v),
        D = node(v, "Divide", 2) ? expand(S, v[2]) : S.constant(1);
      if (!N || !D || !D.terms.length) return open("rational_transform");
      const power = D.terms[0][0][0] / pole.terms[0][0][0];
      if (
        !Number.isSafeInteger(power) ||
        power > 64 ||
        !D.equals(pole.pow(power).scale(D.terms[0][1]))
      )
        return open("frequency_domain_poles");
      if (!N.mul(den).equals(D.mul(num)))
        return open("laplace_moment_identity");
    }
    return {
      status: "proven",
      used: !conditional && used ? [used] : [],
      reason:
        kind === "SinIntegral"
          ? "On the stated half-plane absolute domination permits integrating the sine transform over frequency. The resulting integral of 1/(z²+u²) from 0 to b gives atan(b/z)/z on the branch analytic for Re(z)>0. The sine integral has a nonzero limit at infinity, so the ordinary integral also requires this open half-plane."
          : "Integrating each decaying complex exponential moment gives j!/(s−a±ib)^(j+1). Combining conjugate-frequency terms algebraically gives the submitted rational polynomial identity. Its denominator has poles only on the boundary. On and to the left of it the endpoint terms of the nonzero exponential polynomial have no finite limit.",
      artifact: {
        convention: "unilateral",
        convergence: roc,
        timeInterval: [0, "PositiveInfinity"],
        shift: format(a),
        frequency: format(b),
        timePolynomial: P.toJSON().terms,
        mode: kind,
        reference: "https://dlmf.nist.gov/1.14.iii",
      },
    };
  }
  return {
    value,
    assess,
    domains: { [t]: "real", [s]: domains?.[s] ?? "complex" },
  };
}
