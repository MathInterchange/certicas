// Rational integration in the Weierstrass coordinate t = V/(1+U).
import { type Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { solveRationalColumns } from "./rational-elimination.ts";
import { SparsePolynomial, SparseRing } from "./sparse.ts";
import type { Verdict } from "./trace.ts";
import {
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const circular = ["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"];
const hyperbolic = ["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"];
const eq = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);
const op = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const neg = (a: Formula): Formula => ["Negate", a];
const times = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : op("Multiply", a, b);
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : op("Divide", a, b);
const pow = (a: Formula, n: number): Formula =>
  n === 1 ? a : op("Power", a, n);
const logAbs = (a: Formula): Formula => div(["Ln", pow(a, 2)], 2);
function firstWave(f: Formula): readonly [string, ...Formula[]] | undefined {
  if (typeof f !== "object") return;
  if ((circular.includes(f[0]) || hyperbolic.includes(f[0])) && f.length === 2)
    return f;
  for (const child of f.slice(1)) {
    const angle = firstWave(child);
    if (angle !== undefined) return angle;
  }
}

type Fraction = readonly [SparsePolynomial, SparsePolynomial];
type BasisTerm = {
  value: Formula;
  numerator: SparsePolynomial;
  denominator: SparsePolynomial;
};

// The four rotations preserve dθ. Choose a chart only if its missing point is
// already excluded by the source at every specialization of the parameters.
export function rationalWave(input: Formula, parameters: readonly string[]) {
  const wave = firstWave(input);
  if (!wave || parameters.includes("halfAngleSlot")) return;
  const angle = wave[1],
    hyper = hyperbolic.includes(wave[0]),
    waves = hyper ? hyperbolic : circular;
  const phaseRing = new SparseRing(["x", ...parameters], "lex"),
    phase = expand(phaseRing, angle);
  if (!phase || phase.terms.some(([e]) => e[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(phase, 1));
  if (slope === undefined || slope === 0) return;
  const ring = new SparseRing(["halfAngleSlot", ...parameters], "lex"),
    t = ring.generator("halfAngleSlot"),
    one = ring.constant(1),
    z = ring.constant(0),
    q = one.add(t.pow(2)),
    s: Formula = [waves[0], angle],
    c: Formula = [waves[1], angle];
  const minus = (v: SparsePolynomial) => v.scale([-1n, 1n]);
  const unitCircle = one.sub(t.pow(2)),
    twiceT = t.scale([2n, 1n]);
  const circularCharts = [
    { U: c, V: s, sin: twiceT, cos: unitCircle, seam: [0, -1] },
    { U: s, V: neg(c), sin: unitCircle, cos: minus(twiceT), seam: [-1, 0] },
    {
      U: neg(c),
      V: neg(s),
      sin: minus(twiceT),
      cos: minus(unitCircle),
      seam: [0, 1],
    },
    { U: neg(s), V: c, sin: minus(unitCircle), cos: twiceT, seam: [1, 0] },
  ];
  const charts = hyper
    ? [
        {
          sin: minus(unitCircle),
          cos: q,
          waveDen: twiceT,
          coordinate: ["Exp", angle] as Formula,
          seam: undefined,
        },
      ]
    : circularCharts.map((chart) => ({
        ...chart,
        waveDen: q,
        coordinate: div(chart.V, op("Add", 1, chart.U)),
      }));
  const guards = new Map<string, Formula>();
  function parse(
    f: Formula,
    sn: Fraction,
    cs: Fraction,
    atSeam: boolean,
    exclusions: { seam: boolean },
  ): Fraction | undefined {
    function inverse(expr: Formula, [n, d]: Fraction): Fraction {
      if (atSeam && !n.terms.length) exclusions.seam = true;
      if (!atSeam && typeof expr !== "number" && !(hyper && eq(expr, c)))
        guards.set(JSON.stringify(expr), expr);
      return [d, n];
    }
    const ratio = ([a, b]: Fraction, [c, d]: Fraction): Fraction => [
      a.mul(c),
      b.mul(d),
    ];
    if (typeof f !== "object") {
      const p = expand(ring, f);
      return p && (typeof f === "number" || parameters.includes(f))
        ? [p, one]
        : undefined;
    }
    const [h, a, b] = f;
    if (waves.includes(h) && f.length === 2 && eq(a, angle!)) {
      switch (circular[waves.indexOf(h)]) {
        case "Sin":
          return sn;
        case "Cos":
          return cs;
        case "Sec":
          return inverse(c, cs);
        case "Csc":
          return inverse(s, sn);
        case "Tan":
          return ratio(sn, inverse(c, cs));
        case "Cot":
          return ratio(cs, inverse(s, sn));
      }
    }
    if (
      !["Add", "Subtract", "Multiply", "Divide", "Power", "Negate"].includes(
        h,
      ) ||
      f.length !== (h === "Negate" ? 2 : 3)
    )
      return;
    const left = parse(a, sn, cs, atSeam, exclusions);
    if (!left) return;
    if (h === "Negate") return [minus(left[0]), left[1]];
    if (h === "Power") {
      if (
        typeof b !== "number" ||
        !Number.isInteger(b) ||
        !b ||
        Math.abs(b) > 16
      )
        return;
      const [n, d] = b < 0 ? inverse(a, left) : left;
      return [n.pow(Math.abs(b)), d.pow(Math.abs(b))];
    }
    const right = parse(b, sn, cs, atSeam, exclusions);
    if (!right) return;
    if (h === "Divide") return ratio(left, inverse(b, right));
    if (h === "Multiply") return ratio(left, right);
    const n = left[0].mul(right[1]),
      m = right[0].mul(left[1]);
    return [h === "Add" ? n.add(m) : n.sub(m), left[1].mul(right[1])];
  }
  for (const chart of charts) {
    const exclusions = { seam: false };
    if (
      chart.seam &&
      !parse(
        input,
        [ring.constant(chart.seam[0]), one],
        [ring.constant(chart.seam[1]), one],
        true,
        exclusions,
      )
    )
      return;
    if (chart.seam && !exclusions.seam) continue;
    guards.clear();
    const converted = parse(
      input,
      [chart.sin, chart.waveDen],
      [chart.cos, chart.waveDen],
      false,
      exclusions,
    );
    if (!converted) return;
    const coordinate = chart.coordinate;
    const basis = integrateChart(
      hyper ? converted[0] : converted[0].scale([2n, 1n]),
      converted[1].mul(hyper ? t : q),
      coordinate,
    );
    if (!basis) continue;
    const { terms, coeffs, d, scale, n } = basis;
    const scalar = polynomialFormula(scale);
    if (scalar === undefined) continue;
    let sum: Formula = 0;
    for (const [i, p] of coeffs.entries()) {
      if (!p.terms.length) continue;
      const a = polynomialFormula(p);
      if (a === undefined) return;
      const term = times(a, terms[i].value);
      sum = sum === 0 ? term : op("Add", sum, term);
    }
    const moving = div(div(sum, scalar), slope);
    const value: Formula =
      typeof slope === "number"
        ? moving
        : ["Which", ["Equal", slope, 0], times("x", input), "True", moving];
    const premises = [...guards.values()].map((g, i) => ({
      id: "source-denominator-" + (i + 1),
      expression: mathExpression(op("NotEqual", g, 0)),
    }));
    function assess(candidate: Formula): Verdict {
      const open: Verdict = {
        status: "unchecked",
        reason:
          "The submitted chart primitive or its angular derivative is unverified.",
        open: [
          hyper ? "exponential_chart_derivative" : "half_angle_derivative",
        ],
      };
      if (!eq(candidate, value)) return open;
      let derivative = z;
      for (const [i, term] of terms.entries()) {
        const multiple = d.quotient(term.denominator);
        if (!multiple) return open;
        derivative = derivative.add(
          multiple.mul(term.numerator).mul(coeffs[i]),
        );
      }
      if (!derivative.equals(n)) return open;
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason: hyper
          ? "The exponential coordinate is positive for every real angle and dt/dθ=t. The exact derivative in that coordinate reproduces the original numerator on each component, including the stationary-slope branch."
          : "The source is undefined at the omitted point. On each original component dt/dθ=(1+t²)/2. Differentiating the rational and logarithmic terms gives the transformed numerator exactly. Zero angular slope gives a constant integrand.",
        artifact: {
          coordinate,
          ...(chart.seam ? { seam: chart.seam } : { positiveCoordinate: true }),
          transformedNumerator: n.toJSON(),
          commonDenominator: d.mul(scale).toJSON(),
          derivativeNumerator: derivative.toJSON(),
        },
      };
    }
    return {
      method: hyper
        ? "exponential substitution and rational partial fractions"
        : "Weierstrass substitution and rational partial fractions",
      value: () => value,
      premises,
      assess,
    };
  }
  function integrateChart(
    n: SparsePolynomial,
    den: SparsePolynomial,
    T: Formula,
  ) {
    if (!den.terms.length || !n.terms.length) return;
    let d = one;
    const terms: BasisTerm[] = [];
    const basis = (
      value: Formula,
      numerator: SparsePolynomial,
      denominator: SparsePolynomial,
    ) => terms.push({ value, numerator, denominator });
    // Real poles at 0 and ±1 are the axes in the original angle. The
    // irreducible factor 1+t² gives the logarithm and arctangent terms.
    for (const root of [0, 1, -1, null]) {
      const f = root === null ? q : t.sub(ring.constant(root)),
        F =
          root === null
            ? op("Add", 1, pow(T, 2))
            : root === 0
              ? T
              : op("Subtract", T, root);
      let count = 0,
        quotient: SparsePolynomial | undefined;
      while ((quotient = den.quotient(f))) {
        den = quotient;
        const common = n.quotient(f);
        if (common) n = common;
        else count++;
      }
      d = d.mul(f.pow(count));
      if (!count) continue;
      if (root === null) {
        basis(["Ln", F], t.scale([2n, 1n]), q);
        basis(["Arctan", T], one, q);
        for (let k = 1; k < count; k++) {
          basis(
            div(1, pow(F, k)),
            t.scale([-2n * BigInt(k), 1n]),
            q.pow(k + 1),
          );
          basis(
            div(T, pow(F, k)),
            q.sub(t.pow(2).scale([2n * BigInt(k), 1n])),
            q.pow(k + 1),
          );
        }
      } else {
        basis(logAbs(F), one, f);
        for (let k = 1; k < count; k++)
          basis(div(1, pow(F, k)), one.scale([-BigInt(k), 1n]), f.pow(k + 1));
      }
    }
    if (den.terms.some(([e]) => e[0])) return;
    const degree = n.terms[0][0][0],
      denominatorDegree = d.terms[0][0][0];
    for (let k = 0; k <= degree - denominatorDegree; k++)
      basis(pow(T, k + 1), t.pow(k).scale([BigInt(k + 1), 1n]), one);
    if (!terms.length || terms.length > 40) return;
    const columns = terms.map((term) =>
      d.quotient(term.denominator)!.mul(term.numerator),
    );
    const parameterPowers = new Map<string, readonly number[]>();
    for (const [e] of n.terms)
      parameterPowers.set(e.slice(1).join(","), [0, ...e.slice(1)]);
    const rhs = [...parameterPowers.values()];
    const rows: Rational[][] = Array.from({ length: terms.length }, (_, i) => [
      ...columns.map((p) => p.terms.find(([e]) => e[0] === i)?.[1] ?? zero),
      ...rhs.map(
        (v) =>
          n.terms.find(
            ([e]) => e[0] === i && v.slice(1).every((a, j) => a === e[j + 1]),
          )?.[1] ?? zero,
      ),
    ]);
    const solution = solveRationalColumns(rows, terms.length);
    if (!solution) return;
    const coeffs = terms.map(
      (_, i) =>
        new SparsePolynomial(
          ring,
          rhs.map((v, j) => [v, solution[j][i]]),
        ),
    );
    return { terms, coeffs, d, scale: den, n };
  }
}
