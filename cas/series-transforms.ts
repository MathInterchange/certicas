import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  zero,
  one,
  plus,
  times,
  format,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const unchecked = (id: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted series leaves a coefficient, remainder or domain obligation open.",
  open: [id],
});
const name = (v: unknown): v is string =>
  typeof v === "string" && /^[A-Za-z][A-Za-z0-9_]*$/.test(v);
function coefficient(p: SparsePolynomial, k: number) {
  return p.terms.find(([[j]]) => j === k)?.[1] ?? zero;
}
export function elementaryTaylor(source: Record<string, unknown>) {
  if (Object.keys(source).some((k) => k !== "command")) return;
  const cmd = translate(source.command);
  if (
    !node(cmd, "Series", 4) ||
    cmd[3] !== 0 ||
    !name(cmd[2]) ||
    typeof cmd[4] !== "number" ||
    !Number.isInteger(cmd[4]) ||
    cmd[4] < 0 ||
    cmd[4] > 16
  )
    return;
  const [, input, x, , n] = cmd;
  if (
    !Array.isArray(input) ||
    input.length !== 2 ||
    !["Exp", "Sin", "Cos"].includes(input[0])
  )
    return;
  const R = new SparseRing([x], "lex"),
    X = R.generator(x),
    phase = expand(R, input[1]);
  if (!phase || phase.terms.length !== 1 || phase.terms[0][0][0] !== 1) return;
  const a = phase.terms[0][1],
    h = input[0],
    rem: Formula = ["Power", x, n + 1];
  let p = R.constant(0),
    c = one;
  for (let k = 0; k <= n; k++) {
    const sign =
      h === "Exp" ? 1 : (h === "Sin" ? [0, 1, 0, -1] : [1, 0, -1, 0])[k % 4];
    if (sign) p = p.add(X.pow(k).scale(times(c, [BigInt(sign), 1n])));
    c = times(c, times(a, rational(1n, BigInt(k + 1))));
  }
  const poly = polynomialFormula(p);
  if (poly === undefined) return;
  const value: Formula = ["Add", poly, ["BigO", rem]];
  function assess(v: Formula): Verdict {
    let remainders = 0;
    function strip(f: Formula): Formula {
      if (node(f, "Add", 2)) return ["Add", strip(f[1]), strip(f[2])];
      if (
        (node(f, "BigO", 1) || node(f, "Order", 1)) &&
        JSON.stringify(f[1]) === JSON.stringify(rem)
      ) {
        remainders++;
        return 0;
      }
      return f;
    }
    const q = expand(R, strip(v));
    if (
      !q ||
      remainders !== 1 ||
      q.terms.some(([[k]]) => k > n) ||
      format(coefficient(q, 0)) !== (h === "Sin" ? "0" : "1")
    )
      return unchecked("taylor_jet_and_remainder");
    const dq = differentiateX(q);
    if (
      h !== "Exp" &&
      n >= 1 &&
      format(coefficient(dq, 0)) !== format(h === "Sin" ? a : zero)
    )
      return unchecked("taylor_initial_derivative");
    const residual =
      h === "Exp"
        ? dq.sub(q.scale(a))
        : differentiateX(dq).add(q.scale(times(a, a)));
    if (residual.terms.some(([[k]]) => k < n - (h === "Exp" ? 0 : 1)))
      return unchecked("taylor_differential_recurrence");
    return {
      status: "proven",
      reason:
        "The analytic initial values and the differential equation determine every Taylor coefficient recursively. Substitution of the submitted jet gives zero residual through the required order, and the entire function has the stated remainder at zero.",
      artifact: {
        center: 0,
        degree: n,
        remainderOrder: n + 1,
        initialValue: h === "Sin" ? 0 : 1,
        residual: residual.toJSON(),
      },
    };
  }
  return { value, assess, domains: { [x]: "complex" } };
}

export function polynomialZTransform(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "convention"].includes(k),
    ) ||
    source.convention !== "unilateral"
  )
    return;
  const cmd = translate(source.command);
  if (
    !node(cmd, "ZTransform", 3) ||
    !name(cmd[2]) ||
    !name(cmd[3]) ||
    cmd[2] === cmd[3]
  )
    return;
  const [, f, n, z] = cmd;
  if (JSON.stringify(source.domains) !== JSON.stringify({ [n]: "integer" }))
    return;
  const N = new SparseRing([n], "lex"),
    p = expand(N, f);
  if (!p?.terms.length || p.terms[0][0][0] > 12) return;
  const k = p.terms[0][0][0] + 1;
  const R = new SparseRing([z], "lex"),
    Z = R.generator(z),
    pole = Z.sub(R.constant(1)),
    den = pole.pow(k);
  const samples = Array.from({ length: k }, (_, i) =>
    p.terms.reduce(
      (s, [[j], c]) => plus(s, times(c, [BigInt(i) ** BigInt(j), 1n])),
      zero,
    ),
  );
  // Newton basis p(n) = sum Δ^j p(0) binom(n,j).
  let differences = samples.slice(),
    num = R.constant(0);
  for (let j = 0; j < k; j++) {
    num = num.add(Z.mul(pole.pow(k - j - 1)).scale(differences[0]));
    differences = differences
      .slice(1)
      .map((v, i) => plus(v, times(differences[i], [-1n, 1n])));
  }
  const top = polynomialFormula(num);
  if (top === undefined) return;
  const roc: Formula = ["Greater", ["Abs", z], 1],
    value: Formula = [
      "ConditionalExpression",
      ["Divide", top, ["Power", ["Subtract", z, 1], k]],
      roc,
    ];
  function assess(v: Formula): Verdict {
    if (
      !node(v, "ConditionalExpression", 2) ||
      JSON.stringify(v[2]) !== JSON.stringify(roc) ||
      !node(v[1], "Divide", 2)
    )
      return unchecked("unilateral_transform_with_region");
    const a = expand(R, v[1][1]),
      b = expand(R, v[1][2]);
    if (
      !a ||
      !b?.terms.length ||
      !b.equals(pole.pow(b.terms[0][0][0]).scale(b.terms[0][1]))
    )
      return unchecked("no_extra_poles");
    // Independently convolve the first k samples with (1-1/z)^k. All later
    // coefficients vanish by the kth finite difference of a degree k-1 polynomial.
    let numerator = R.constant(0);
    for (let i = 0; i < k; i++) {
      let c: Rational = zero;
      for (let j = 0; j <= i; j++)
        c = plus(c, times(coefficient(den, k - j), samples[i - j]));
      numerator = numerator.add(Z.pow(k - i).scale(c));
    }
    if (!a.mul(den).equals(b.mul(numerator)))
      return unchecked("generating_function_coefficients");
    return {
      status: "proven",
      reason:
        "The kth finite difference annihilates the polynomial sequence. Multiplication by (1−1/z)^k gives the checked startup coefficients. A nonzero polynomial sequence is absolutely summable with this weight exactly for |z|>1; on the unit circle its terms do not tend to zero.",
      artifact: {
        firstIndex: 0,
        regionOfConvergence: roc,
        finiteDifferenceOrder: k,
        initialSamples: samples.map(format),
      },
    };
  }
  return { value, assess, domains: { [n]: "integer", [z]: "complex" } };
}
