import { sineCosineTaylor } from "./composed-taylor.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  times,
  plus,
  rational,
  zero,
  one,
  format,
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
const open = (id: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted expression leaves an analytic identity or a domain obligation open.",
  open: [id],
});
function lambert(series: Formula, required: unknown) {
  if (
    !node(series, "Series", 4) ||
    !node(series[1], "LambertW", 1) ||
    series[3] !== 0
  )
    return;
  const [, arg, x, , n] = series;
  if (
    typeof x !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(x) ||
    typeof n !== "number" ||
    !Number.isSafeInteger(n) ||
    n < 0 ||
    n > 32
  )
    return;
  if (
    required !== undefined &&
    required !== "polynomial through degree " + n &&
    !(required === "polynomial through degree five" && n === 5)
  )
    return;
  const R = new SparseRing([x], "lex"),
    g = expand(R, arg[1]);
  if (!g || g.terms.some(([[j]]) => j === 0)) return;
  const truncated = (p: SparsePolynomial) =>
    R.fromTerms(
      p.terms.filter(([[j]]) => j <= n).map(([deg, c]) => [deg, format(c)]),
    );
  const input = truncated(g);
  let F = R.constant(0),
    term = R.constant(1),
    fact = 1n;
  for (let k = 1; k <= n; k++) {
    term = truncated(term.mul(input));
    fact *= BigInt(k);
    F = F.add(term.scale(rational((-BigInt(k)) ** BigInt(k - 1), fact)));
  }
  let value: Formula = 0;
  for (const [[j], c] of F.terms) {
    const p: Formula = j === 1 ? x : ["Power", x, j];
    const coefficient = numberValue(c),
      term: Formula = coefficient === 1 ? p : ["Multiply", coefficient, p];
    value = value === 0 ? term : ["Add", value, term];
  }
  const order = n;
  function assess(candidate: Formula): Verdict {
    const p = expand(R, translate(candidate));
    if (!p || p.terms.some(([[j]]) => j === 0 || j > order))
      return open("zero_constant_and_requested_degree");
    // E=exp(P) obeys E'=P'E. Compute its coefficients without invoking
    // the Lagrange formula that produced the proposed polynomial.
    const E: Rational[] = [one];
    for (let k = 1; k <= order; k++) {
      let v = zero;
      for (const [[j], c] of p.terms)
        if (j <= k) v = plus(v, times(times(c, [BigInt(j), 1n]), E[k - j]));
      E.push(times(v, rational(1n, BigInt(k))));
    }
    const e = R.fromTerms(E.map((c, k) => [[k], format(c)])),
      residual = truncated(p.mul(e)).sub(input);
    if (residual.terms.length)
      return {
        ...open("inverse_series_coefficients"),
        artifact: { residual: residual.toJSON().terms },
      };
    return {
      status: "proven",
      reason:
        "The polynomial has zero constant term and the requested degree bound. Composing it with w exp(w) recovers the input modulo the next power. The derivative of w exp(w) at zero is one, which gives a unique inverse series for the analytic branch W₀.",
      artifact: {
        center: 0,
        order: n,
        modulus: ["Power", x, order + 1],
        branch: 0,
        compositionResidual: 0,
        reference: "https://dlmf.nist.gov/4.13",
      },
    };
  }
  return { value, assess, domains: { [x]: "complex" } };
}
function logarithmicGauss(f: Formula, required: unknown) {
  if (
    !node(f, "Hypergeometric2F1", 4) ||
    (required !== undefined && required !== "elementary closed form")
  )
    return;
  const [, a, b, c, x] = f,
    m = a === 1 ? b : b === 1 ? a : undefined;
  if (
    typeof m !== "number" ||
    !Number.isSafeInteger(m) ||
    m < 1 ||
    m > 32 ||
    c !== m + 1 ||
    typeof x !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(x)
  )
    return;
  const log: Formula = ["Ln", ["Subtract", 1, x]];
  const R = new SparseRing([x, "Log"], "lex"),
    X = R.generator(x);
  const atoms = new Map([
    [JSON.stringify(log), "Log"],
    [JSON.stringify(x), x],
  ]);
  let N = R.generator("Log").scale([-1n, 1n]),
    num: Formula = ["Negate", log];
  for (let k = 1; k < m; k++) {
    N = N.sub(X.pow(k).scale(rational(1n, BigInt(k))));
    num = ["Subtract", num, ["Divide", k === 1 ? x : ["Power", x, k], k]];
  }
  N = N.scale([BigInt(m), 1n]);
  const denominator = X.pow(m),
    value: Formula = [
      "Which",
      ["Equal", x, 0],
      1,
      "True",
      [
        "Divide",
        m === 1 ? num : ["Multiply", m, num],
        m === 1 ? x : ["Power", x, m],
      ],
    ];
  const read = (q: Formula) => expand(R, renameAtoms(q, atoms));
  const refute = (reason: string): Verdict => ({
    status: "refuted",
    point: { [x]: { numerator: "0", denominator: "1" } },
    reason,
  });
  function assess(candidate: Formula): Verdict {
    const v = translate(candidate);
    if (
      !node(v, "Which", 4) ||
      !same(v[1], ["Equal", x, 0]) ||
      v[3] !== "True"
    ) {
      if (node(v, "Divide", 2)) {
        const divisor = read(v[2]);
        if (divisor && divisor.terms.every(([[j, k]]) => j + k > 0))
          return refute(
            "At zero the submitted denominator vanishes, while the defining hypergeometric series has value one.",
          );
      }
      return open("removable_origin");
    }
    const atOrigin = read(v[2]);
    if (!atOrigin?.equals(R.constant(1))) {
      if (atOrigin && atOrigin.terms.every(([[j, k]]) => j + k === 0))
        return refute(
          "The candidate assigns the wrong value at zero, where the constant series coefficient is one.",
        );
      return open("origin_value");
    }
    if (!node(v[4], "Divide", 2)) return open("logarithmic_quotient");
    const u = read(v[4][1]),
      d = read(v[4][2]);
    if (
      !u ||
      !d ||
      d.terms.length !== 1 ||
      d.terms[0][0][1] !== 0 ||
      !u.mul(denominator).equals(N.mul(d))
    )
      return open("quotient_and_definedness");
    return {
      status: "proven",
      reason:
        "The hypergeometric coefficients are m/(m+j). Removing the first m−1 terms of −log(1−x) and dividing by x^m gives this series. The quotient and the series have the same analytic continuation from zero, with matched boundary values on the same side of the logarithmic cut. The explicit origin branch restores the value one.",
      artifact: {
        upper: [1, m],
        lower: c,
        originValue: 1,
        logarithmicSingularity: 1,
        branch: "principal analytic continuation from zero",
        reference: "https://dlmf.nist.gov/15.2",
      },
    };
  }
  return { value, assess, domains: { [x]: "complex" } };
}
function composedSeries(series: Formula, required: unknown) {
  if (
    !node(series, "Series", 4) ||
    typeof series[2] !== "string" ||
    typeof series[3] !== "number" ||
    typeof series[4] !== "number" ||
    (required !== undefined &&
      required !== "polynomial through degree " + series[4])
  )
    return;
  const [_, input, x, center, order] = series;
  const study = sineCosineTaylor(input, x, center, order);
  if (study)
    return {
      get value() {
        return study.value();
      },
      assess: study.assess,
      domains: { [x]: "complex" },
    };
}
export function analyticSeries(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "requiredForm"].includes(k),
    ) ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  const cmd = translate(source.command);
  const study = node(cmd, "Normal", 1)
    ? (lambert(cmd[1], source.requiredForm) ??
      composedSeries(cmd[1], source.requiredForm))
    : node(cmd, "Simplify", 1)
      ? logarithmicGauss(cmd[1], source.requiredForm)
      : undefined;
  if (!study) return;
  const d = source.domains;
  if (
    d !== undefined &&
    (!d ||
      typeof d !== "object" ||
      Array.isArray(d) ||
      Object.entries(d).some(
        ([k, v]) =>
          !Object.hasOwn(study.domains, k) || (v !== "complex" && v !== "real"),
      ))
  )
    return;
  return study;
}
