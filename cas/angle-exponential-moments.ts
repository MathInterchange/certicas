import { type Formula as F } from "./logarithmic.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { chartMatch } from "./regular-charts.ts";
import { certificate } from "./chain-products.ts";
import type { Verdict } from "./trace.ts";
const x = "x",
  I = "ImaginaryUnit",
  pow = (v: F, k: F): F => ["Power", v, k],
  E = (v: F): F => ["Exp", v],
  neg = (v: F): F => ["Negate", v],
  ln = (v: F): F => ["Ln", v];
const pos = (v: F): F => ["Greater", v, 0],
  nz = (v: F): F => ["NotEqual", v, 0],
  regular = (f: F): F => ["HolomorphicExpression", f, x];
const affine = (a: F, b: F): F => add(a, mul(b, x)),
  logMonomial = (c: F, n: F): F => ln(mul(c, pow(x, n)));
const chooseZero = (v: F, zero: F, other: F): F => [
  "Which",
  ["Equal", v, 0],
  zero,
  "True",
  other,
];
const gauss = (a: F, b: F, z: F): F => [
  "Hypergeometric2F1",
  a,
  b,
  add(1, b),
  z,
];
// When multiplied by exp(k u), this differentiates to exp(k u) u^p.
// Kummer's transformation keeps the large exponential outside the series.
const moment = (u: F, p: F, k: F): F =>
  mul(div(pow(u, add(p, 1)), add(p, 1)), [
    "Hypergeometric1F1",
    1,
    add(p, 2),
    neg(mul(k, u)),
  ]);
const kummerProof =
  "For p>−1 the Taylor coefficients of u^(p+1) M(p+1;p+2;ku)/(p+1) differentiate to u^p exp(ku). Kummer's transformation yields the normalized moment in the submitted expression, including k=0.";
function obstruction(
  study: ReturnType<typeof certificate>,
  method: string,
  why: string,
) {
  return {
    ...study,
    proofMethod: method,
    nonElementarity: (): Verdict => ({
      status: "proven",
      reason: why,
      used: study.premises.map((p) => p.id),
      artifact: { criterion: method },
    }),
  };
}

export function exponentialChartMoments(input: F, params: readonly string[]) {
  const match = (p: F) => chartMatch(p, input, params);
  const th = affine("$c", "$d"),
    tan: F = ["Tan", th];
  const weighted = match(
    div(pow(add("$a", mul(mul(I, "$a"), tan)), "$m"), pow(tan, div(1, 2))),
  );
  if (weighted) {
    const { a, c, d, m } = weighted,
      t: F = ["Sqrt", ["Tan", affine(c, d)]];
    const blocks: F = ["List", ["List", 1, 0, I], ["List", 1, 0, neg(I)]];
    const value = mul(
      div(mul(2, pow(a, m)), d),
      mul(t, [
        "PolynomialLauricellaMoment",
        blocks,
        ["List", sub(m, 1), -1],
        ["List"],
        0,
        t,
      ]),
    );
    return certificate(
      value,
      [pos(a), nz(d), pos(["Tan", affine(c, d)])],
      "reduce a tangent power to two quadratic Euler factors",
      "Set t=√tan(θ). The Jacobian 2t/(d(1+t⁴)) cancels the submitted square root. Factoring 1+t⁴=(1+it²)(1−it²) yields a quadratic Lauricella moment. Both factors have real part one along the real segment from 0 to t; a positive a preserves the principal power. The endpoint derivative supplies the original integrand.",
      { coordinate: t, blocks },
    );
  }
  const half = div(3, 2),
    acos: F = ["Arccos", add(1, mul("$d", pow(x, 2)))],
    base = add("$a", mul("$b", acos));
  for (const inverse of [false, true]) {
    const m = match(inverse ? div(1, pow(base, 3)) : pow(base, half));
    if (!m) continue;
    const { a, b, d } = m,
      v = add(1, mul(d, pow(x, 2))),
      angle: F = ["Arccos", v],
      u = add(a, mul(b, angle)),
      w = div(angle, 2);
    const piece = (sign: number) => {
      const k = div(mul(sign, I), mul(2, b)),
        factor = E(mul(mul(sign, I), w));
      if (!inverse) return mul(factor, moment(u, half, k));
      const ku = mul(k, u);
      return div(
        sub(
          mul(mul(E(neg(mul(k, a))), pow(k, 2)), ["ExpIntegralEi", ku]),
          mul(factor, add(div(k, u), div(1, pow(u, 2)))),
        ),
        2,
      );
    };
    const value = mul(
      div(["Sqrt", div(-2, d)], mul(4, b)),
      add(piece(1), piece(-1)),
    );
    const study = certificate(
      value,
      [pos(x), ["Less", d, 0], ["Greater", v, -1], nz(b), pos(u)],
      "integrate powers of a quadratic inverse cosine in the half-angle",
      "On this real interval x=√(−2/d) sin((u−a)/(2b)). The resulting cosine is the sum of two exponential modes. " +
        (inverse
          ? "Two integrations by parts give the inverse cubic moment from Ei(ku), whose derivative is exp(ku)/u."
          : kummerProof),
      { coordinate: u, exponent: inverse ? -3 : half },
    );
    return obstruction(
      study,
      "Liouville exponential coefficient criterion",
      inverse
        ? "Each nonzero Fourier mode separately requires rational R with R′+kR=u⁻³. Its pole at zero must have order two, and matching orders −3 and −2 leaves a nonzero simple-pole coefficient at −1. Other finite poles are impossible. Thus no elementary primitive exists."
        : "With s=√u each mode requires a rational solution R′+2ksR=2s⁴. Finite poles are impossible. The polynomial coefficients in degrees four and two force a nonzero constant term in the residual, so no such solution exists. The two opposite exponential degrees cannot cancel this obstruction.",
    );
  }
  const shPhase = mul("$d", add("$a", mul("$b", logMonomial("$c", "$n"))));
  const shi = match(mul(pow(x, 2), ["SinhIntegral", shPhase]));
  if (shi) {
    const { a, b, c, d, n } = shi,
      u = mul(d, add(a, mul(b, logMonomial(c, n)))),
      k = mul(d, mul(b, n)),
      r = div(3, k);
    const P = (s: F) => chooseZero(s, ln(u), ["ExpIntegralEi", mul(s, u)]);
    const value = sub(
      div(mul(pow(x, 3), ["SinhIntegral", u]), 3),
      mul(
        div(mul(pow(x, 3), E(neg(mul(r, u)))), 6),
        sub(P(add(r, 1)), P(sub(r, 1))),
      ),
    );
    return certificate(
      value,
      [pos(x), pos(c), nz(k), pos(u)],
      "reduce a logarithmic Shi moment to two exponential integrals",
      "Integration by parts uses Shi′(u)=sinh(u)/u and u′=k/x. The quantity x³exp(−3u/k) is constant. Splitting sinh(u) gives two Ei terms; a zero exponential rate contributes log(u). On negative real Ei arguments the real determination has the same derivative.",
      { coordinate: u, rate: k },
    );
  }
  const single = match(
    mul(
      pow(affine("$c", "$d"), "$m"),
      add("$a", mul(mul(I, "$a"), ["Sinh", affine("$e", "$f")])),
    ),
  );
  if (single) {
    const { a, c, d, m, e, f } = single,
      u = affine(c, d),
      v = affine(e, f),
      k = div(f, d);
    const harmonic = sub(
      mul(E(v), moment(u, m, k)),
      mul(E(neg(v)), moment(u, m, neg(k))),
    );
    const value = mul(
      div(a, d),
      add(div(pow(u, add(m, 1)), add(m, 1)), mul(div(I, 2), harmonic)),
    );
    return certificate(
      value,
      [nz(d), pos(u), ["Greater", m, -1]],
      "integrate an affine-power weighted hyperbolic wave",
      "With u=c+dx the slopes of the positive and negative exponential modes are ±f/d. " +
        kummerProof,
      { coordinate: u, degree: m, rate: k },
    );
  }
  const logBase = mul("$h", add("$e", mul("$f", logMonomial("$g", "$m"))));
  for (const head of ["Sinh", "Cosh"]) {
    const m = match(
      mul(mul(pow(mul("$i", x), "$r"), pow(logBase, "$q")), [head, shPhase]),
    );
    if (!m) continue;
    const { a, b, c, d, e, f, g, h, i, r, q } = m,
      u = mul(h, add(e, mul(f, logMonomial(g, m.m)))),
      v = mul(d, add(a, mul(b, logMonomial(c, m.n))));
    const k = mul(h, mul(f, m.m)),
      rate = mul(d, mul(b, m.n));
    const mode = (s: number) =>
      mul(E(mul(s, v)), moment(u, q, div(add(add(1, r), mul(s, rate)), k)));
    const vout = mul(
      div(mul(x, pow(mul(i, x), r)), mul(2, k)),
      head === "Sinh" ? sub(mode(1), mode(-1)) : add(mode(1), mode(-1)),
    );
    return certificate(
      vout,
      [pos(x), pos(c), pos(g), pos(i), pos(u), nz(k), ["Greater", q, -1]],
      "integrate two hyperbolic exponential modes in a logarithmic coordinate",
      "With u=h(e+f log(g x^m)), du=k dx/x. Each x(ix)^r exp(±v) is an exponential of u with the displayed rate. " +
        kummerProof,
      { coordinate: u, logarithmicSlope: k, phaseSlope: rate },
    );
  }
  const L = logMonomial("$c", "$n"),
    beta: F = [
      "Sqrt",
      div(mul(div(-1, 4), pow(add(1, "$m"), 2)), pow("$n", 2)),
    ];
  const resonance = match(
    mul(pow(x, "$m"), pow(["Cos", add("$a", mul(L, beta))], 2)),
  );
  if (resonance) {
    const { m, a, c, n } = resonance,
      p = add(m, 1),
      B = mul(I, ["Abs", div(p, mul(2, n))]),
      phase = add(a, mul(logMonomial(c, n), B));
    const mode = (s: number) => {
      const j = mul(s * 2, I);
      const integral: F = [
        "Which",
        pos(mul(s, mul(p, n))),
        ln(x),
        "True",
        div(1, mul(2, p)),
      ];
      return mul(E(mul(j, phase)), integral);
    };
    const value = mul(
      pow(x, p),
      add(div(1, mul(2, p)), div(add(mode(1), mode(-1)), 4)),
    );
    return certificate(
      value,
      [pos(x), pos(c), nz(n), nz(p)],
      "integrate resonant Fourier modes on the logarithmic axis",
      "cos² has frequencies 0 and ±2. For t=log(x) the three modes have constant logarithmic rates p and p±2inB. The principal root is i|p/(2n)|. The resonant sign satisfies s·p·n>0 and integrates to t times its constant mode. The opposite rate is 2p.",
      { exponent: p, phase },
    );
  }
  const acsc = match(mul(E(["Arccsc", mul("$a", x)]), x));
  if (acsc) {
    const { a } = acsc,
      u: F = ["Arccsc", mul(a, x)],
      z = E(mul(mul(2, I), u)),
      r = div(1, mul(2, I));
    const mode = (j: number) => {
      const h = add(j, r);
      return mul(div(pow(z, j), h), gauss(3, h, z));
    };
    const value = mul(div(mul(-2, E(u)), pow(a, 2)), add(mode(1), mode(2)));
    return obstruction(
      certificate(
        value,
        [["Greater", mul(a, x), 1]],
        "exponential coordinate for a principal inverse cosecant",
        "On this interval x=csc(u)/a. With z=exp(2iu) the differential becomes −2 exp(u)(1+z) dz/(a²(1−z)³). The Gauss identity for a binomial moment integrates its two summands; exp(u) has logarithmic derivative r/z in this coordinate. The arc lies off the Gauss cut.",
        { coordinate: z, rate: r },
      ),
      "Liouville exponential coefficient criterion",
      "For r=1/(2i), exp(u)=z^r is a transcendental exponential generator. Its rational coefficient would require R′+r R/z=(1+z)/(z−1)³. Locally at z=1, z^r(1+z)/(z−1)³ has nonzero residue r² on the analytic sheet, whereas the derivative of z^r R has zero residue there.",
    );
  }
  const phaseTemplate = mul(
    "$d",
    add("$a", mul("$b", logMonomial("$c", "$n"))),
  );
  const tangent = match(mul(x, ["Tan", phaseTemplate]));
  if (tangent) {
    const { a, b, c, d, n } = tangent,
      v = mul(d, add(a, mul(b, logMonomial(c, n)))),
      z = E(mul(mul(2, I), v)),
      k = mul(mul(2, I), mul(d, mul(b, n))),
      s = div(2, k);
    const value = mul(
      div(pow(x, 2), 2),
      add(neg(I), mul(mul(2, I), gauss(1, s, neg(z)))),
    );
    const study = certificate(
      value,
      [pos(c), nz(k), regular(input), regular(value)],
      "reduce a logarithmic tangent phase to a Gauss binomial moment",
      "On each regular logarithmic chart z′=kz/x and tan(v)=−i+2i/(1+z). The coefficient identity for Gauss(1,s;1+s;−z) integrates x/(1+z) when s=2/k and extends to the specified principal branch. Nonzero imaginary k excludes parameter poles.",
      { coordinate: z, rate: k },
    );
    return {
      ...obstruction(
        study,
        "Liouville residue at the moving exponential pole",
        "Here z is a transcendental power of x because k is nonzero and purely imaginary. At the normal prime z+1 the differential residue of 2ix/(1+z) for the derivation z′=kz/x is −2ix²/k, which is not constant. A derivative contributes no reduced simple residue there, while logarithmic derivatives can only contribute constants.",
      ),
      complexVariable: true,
    };
  }
}
