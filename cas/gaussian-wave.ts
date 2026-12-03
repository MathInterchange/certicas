// Rational differentials in Q(i,parameters)(t). Split the two coefficients
// of 1,i before integrating so both Laurent sums have real coefficients.
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import { slopeOf } from "./affine-power.ts";
import { type Formula as F } from "./logarithmic.ts";
import {
  coefficients,
  rationalFraction,
  poleStudy,
  poleSum,
  plusF,
  timesF,
  overF,
} from "./laurent-poles.ts";
import { trimCommon } from "./parametric-wave-field.ts";

const I = "ImaginaryUnit";
const circ = ["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"];
const hyp = ["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"];

export function gaussianWave(input: F, params: readonly string[]) {
  if (!JSON.stringify(input).includes('"ImaginaryUnit"') || params.includes(I))
    return;
  const u: F = "x",
    s: F = ["Power", u, 2],
    sum: F = ["Add", 1, s],
    diff: F = ["Subtract", 1, s],
    twice = timesF(2, u);
  let angle: F | undefined,
    hyper = false;
  function replace(f: F): F | undefined {
    if (typeof f === "number") return Number.isSafeInteger(f) ? f : undefined;
    if (typeof f === "string")
      return f === I || params.includes(f) ? f : undefined;
    const [h, a] = f,
      j = circ.includes(h) ? circ.indexOf(h) : hyp.indexOf(h);
    if (j >= 0) {
      const hmode = hyp.includes(h);
      if (
        f.length !== 2 ||
        (angle !== undefined &&
          (hyper !== hmode || JSON.stringify(angle) !== JSON.stringify(a)))
      )
        return;
      angle = a;
      hyper = hmode;
      const sn = hyper ? (["Subtract", s, 1] as F) : twice,
        cs = hyper ? sum : diff,
        d = hyper ? twice : sum;
      return [
        overF(sn, d),
        overF(cs, d),
        overF(sn, cs),
        overF(cs, sn),
        overF(d, cs),
        overF(d, sn),
      ][j];
    }
    if (
      !["Power", "Negate", "Add", "Subtract", "Multiply", "Divide"].includes(h)
    )
      return;
    if (
      h === "Power" &&
      !(
        typeof f[2] === "number" &&
        Number.isSafeInteger(f[2]) &&
        Math.abs(f[2]) <= 8
      )
    )
      return;
    const args = f.slice(1).map(replace);
    if (args.some((v) => v === undefined)) return;
    return [h, ...(args as F[])];
  }
  const pulled = replace(input);
  if (pulled === undefined || angle === undefined) return;
  const slope = slopeOf(angle, params);
  if (slope === undefined || slope === 0) return;
  const ring = new SparseRing(["x", I, ...params], "lex"),
    real = new SparseRing(["x", ...params], "lex");
  const rat = rationalFraction(
    timesF(pulled, hyper ? overF(1, u) : overF(2, sum)),
    ring,
    new Map(),
  );
  if (!rat) return;
  function split(p: SparsePolynomial) {
    return [0, 1].map(
      (parity) =>
        new SparsePolynomial(
          real,
          p.terms.flatMap(([[k, i, ...v], c]) =>
            i % 2 === parity
              ? [[[k, ...v], i % 4 >= 2 ? [-c[0], c[1]] : c] as const]
              : [],
          ),
        ),
    );
  }
  const [a, b] = split(rat[0]),
    [c, d] = split(rat[1]);
  const norm = c.pow(2).add(d.pow(2));
  if (!norm.terms.length) return;
  const t: F = hyper ? ["Exp", angle] : ["Tan", overF(angle, 2)];
  const part = (n: SparsePolynomial): F | undefined => {
    if (!n.terms.length) return 0;
    const [v, w] = trimCommon([n, norm]).map(coefficients);
    return v && w ? poleSum(v, w, t) : undefined;
  };
  const re = part(a.mul(c).add(b.mul(d))),
    im = part(b.mul(c).sub(a.mul(d)));
  if (re === undefined || im === undefined) return;
  const value = overF(plusF(re, im === 0 ? 0 : timesF(I, im)), slope);
  const guards: F[] = [
    ["HolomorphicExpression", input, "x"],
    ["HolomorphicExpression", value, "x"],
  ];
  if (typeof slope !== "number") guards.unshift(["NotEqual", slope, 0]);
  const study = poleStudy(
    value,
    guards,
    "integrate the real and imaginary rational half-angle coefficients",
    "Substitution uses the displayed phase and its exact affine slope. The Jacobian in the angle is 2/(1+t²) for t=tan(theta/2), or 1/t for t=exp(theta). Reduction modulo i²+1 and multiplication by the denominator conjugate give two real-coefficient rational differentials. The regular-chart premise excludes original poles, chart poles and logarithmic cuts.",
    { phase: angle, slope, coordinate: t, quadraticRelation: "i²+1=0" },
  );
  return { ...study, complexVariable: true };
}
