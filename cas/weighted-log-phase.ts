import { monomialDilation } from "./monomial-dilation.ts";
import { logPhase } from "./log-phase.ts";
import { SparseRing } from "./sparse.ts";
import { expand, differentiateX } from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

function node(
  e: Formula,
  h: string,
  n: number,
): e is readonly [string, ...Formula[]] {
  return Array.isArray(e) && e[0] === h && e.length === n + 1;
}
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const neg = (a: Formula): Formula => ["Negate", a];
const sq = (a: Formula): Formula => ["Power", a, 2];
const logAbs: Formula = ["Ln", ["Abs", "x"]];
const split = (d: Formula, atZero: Formula, regular: Formula): Formula => [
  "Which",
  ["Equal", d, 0],
  atZero,
  "True",
  regular,
];
export function weightedLogPhase(
  input: Formula,
  parameters: readonly string[],
) {
  if (!node(input, "Multiply", 2)) return;
  const [w, term] = node(input[1], "Power", 2)
    ? [input[1], input[2]]
    : [input[2], input[1]];
  if (
    !node(w, "Power", 2) ||
    !node(w[1], "Multiply", 2) ||
    typeof w[2] !== "string" ||
    !parameters.includes(w[2])
  )
    return;
  const base = w[1],
    m = w[2],
    scale = base[1] === "x" ? base[2] : base[2] === "x" ? base[1] : undefined;
  if (typeof scale !== "string" || !parameters.includes(scale)) return;
  const log = logPhase(term, parameters);
  if (!log || log.reciprocal) return;
  const { phase: q, wave, argument, logarithmicSlope: K } = log;
  const X = mul("x", w),
    r = add(m, 1);
  const circular = wave === "Sin" || wave === "Cos",
    hyper = wave === "Sinh" || wave === "Cosh";
  const other: Formula = [wave === "Sin" ? "Cos" : "Sin", q];
  const d = circular ? add(sq(r), sq(K)) : r;
  function exponentialBranch(sign: number) {
    const z = mul(X, ["Exp", sign === 1 ? q : neg(q)]),
      den = add(r, sign === 1 ? K : neg(K));
    return split(den, mul(z, logAbs), div(z, den));
  }
  function value(): Formula {
    if (hyper)
      return div(
        [
          wave === "Sinh" ? "Subtract" : "Add",
          exponentialBranch(1),
          exponentialBranch(-1),
        ],
        2,
      );
    if (circular)
      return split(
        d,
        mul(mul(X, term), logAbs),
        div(
          mul(X, add(mul(r, term), mul(wave === "Sin" ? neg(K) : K, other))),
          d,
        ),
      );
    return split(
      r,
      mul(X, ["Subtract", mul(q, logAbs), mul(div(K, 2), sq(logAbs))]),
      div(mul(X, ["Subtract", mul(r, q), K]), sq(r)),
    );
  }

  let variable = "Phase";
  const source = JSON.stringify(input);
  while (
    parameters.includes(variable) ||
    source.includes(JSON.stringify(variable))
  )
    variable += "Z";
  const ring = new SparseRing([variable, ...parameters], "lex"),
    R = expand(ring, r)!,
    k = expand(ring, K)!;
  // Read submitted coefficients without accepting x-dependent denominators or
  // undeclared parameters. Substitution is limited to the exact original phase.
  function read(f: Formula, substitute = false) {
    if (JSON.stringify(f).includes(JSON.stringify(variable))) return;
    function replace(v: Formula): Formula {
      if (same(v, q)) return variable;
      if (typeof v !== "object") return v;
      const [h, ...args] = v;
      return [h, ...args.map(replace)];
    }
    return expand(ring, substitute ? replace(f) : f);
  }
  function branches(f: Formula, den: ReturnType<typeof ring.constant>) {
    if (
      node(f, "Which", 4) &&
      f[3] === "True" &&
      node(f[1], "Equal", 2) &&
      f[1][2] === 0 &&
      read(f[1][1])?.equals(den)
    )
      return { zero: f[2], regular: f[4] };
  }
  function assess(candidate: Formula): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason: "A derivative, resonance or real power domain remains open.",
      open: [id],
    });
    if (hyper) {
      if (
        !node(candidate, "Divide", 2) ||
        candidate[2] !== 2 ||
        !node(candidate[1], wave === "Sinh" ? "Subtract" : "Add", 2)
      )
        return open("signed_exponentials");
      for (const [f, sign] of [
        [candidate[1][1], 1],
        [candidate[1][2], -1],
      ] as const) {
        const den = R.add(k.scale([BigInt(sign), 1n])),
          z = mul(X, ["Exp", sign === 1 ? q : neg(q)]),
          b = branches(f, den);
        if (
          !b ||
          !same(b.zero, mul(z, logAbs)) ||
          !node(b.regular, "Divide", 2) ||
          !same(b.regular[1], z) ||
          !read(b.regular[2])?.equals(den)
        )
          return open("resonant_exponential_derivative");
      }
    } else {
      const den = circular ? R.pow(2).add(k.pow(2)) : R,
        b = branches(candidate, den);
      if (
        !b ||
        !node(b.regular, "Divide", 2) ||
        !node(b.regular[1], "Multiply", 2) ||
        !same(b.regular[1][1], X)
      )
        return open("weighted_logarithmic_branches");
      const numer = b.regular[1][2],
        divisor = read(b.regular[2]);
      if (circular) {
        if (
          !same(b.zero, mul(mul(X, term), logAbs)) ||
          !divisor?.equals(den) ||
          !node(numer, "Add", 2) ||
          !node(numer[1], "Multiply", 2) ||
          !same(numer[1][2], term) ||
          !node(numer[2], "Multiply", 2) ||
          !same(numer[2][2], other)
        )
          return open("circular_resonance");
        const u = read(numer[1][1]),
          v = read(numer[2][1]),
          signed = k.scale([wave === "Sin" ? 1n : -1n, 1n]);
        if (
          !u ||
          !v ||
          !R.mul(u).sub(signed.mul(v)).equals(den) ||
          R.mul(v).add(signed.mul(u)).terms.length
        )
          return open("two_wave_coefficients");
      } else {
        if (
          !node(b.zero, "Multiply", 2) ||
          !same(b.zero[1], X) ||
          !node(b.zero[2], "Subtract", 2) ||
          !same(b.zero[2][1], mul(q, logAbs)) ||
          !node(b.zero[2][2], "Multiply", 2) ||
          !same(b.zero[2][2][2], sq(logAbs)) ||
          !read(b.zero[2][2][1])?.equals(k.scale([1n, 2n]))
        )
          return open("minus_one_weight");
        const p = read(numer, true);
        if (
          !p ||
          !divisor?.equals(R.pow(2)) ||
          !R.mul(p)
            .add(k.mul(differentiateX(p)))
            .equals(divisor.mul(ring.generator(variable)))
        )
          return open("weighted_phase_identity");
      }
    }
    return {
      status: "proven",
      used: [argument === "x" ? "positive-base" : "log-positive"],
      reason:
        "On each open half-line, positive dilation of x preserves the determination of the original weight W and scales it by t^m. Differentiating at t=1 gives x W′=m W. A zero scale gives a constant weight, zero unless m=0. The positive logarithm has constant Euler derivative because log(c xⁿ)=log|c|+n log|x| on its domain. The checked regular and resonant coefficients give the submitted integrand. At any admitted origin the phase is constant, m≥0 and no resonant denominator vanishes. The difference quotient of x W/(m+1) tends to W(0) along each admitted side.",
      artifact: {
        weightDilation: monomialDilation(w, m, parameters),
        atZero:
          argument === "x"
            ? "excluded by the logarithm"
            : {
                phaseExponent: 0,
                weightExponent: ["GreaterEqual", m, 0],
                activeDenominator: r,
                reducedPrimitive: div(mul(X, term), r),
              },
        weight: w,
        phase: q,
        logarithmicSlope: K,
        raisedExponent: r,
        wave: wave ?? "affine logarithm",
      },
    };
  }
  return { value, assess, base, argument };
}
