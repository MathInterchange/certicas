// Descend a rational differential from the quadratic extension z²=g(y)
// to Q(parameters)(y). Keep the original division guards at specialization.
import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { rationalCoordinate } from "./parametric-division.ts";
import { mathExpression } from "./mathjson.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import {
  zero,
  type Rational,
  gcdPoly,
  quotientRemainder,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
const circle = ["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"],
  hyper = ["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"];
const key = (f: Formula) => JSON.stringify(f);
const at = (f: Formula, x: Formula): Formula =>
  f === "x"
    ? x
    : typeof f !== "object"
      ? f
      : [f[0], ...f.slice(1).map((a) => at(a, x))];
type Ratio = readonly [SparsePolynomial, SparsePolynomial];
export function trimCommon([n, d]: Ratio): Ratio {
  // Remove a common Q[y] factor across every coefficient monomial. Division
  // involves only fixed rational numbers and remains valid at degree drops.
  const blocks = [n, d].map((p) => {
    const polys = new Map<string, Polynomial>();
    for (const [[i, ...params], c] of p.terms) {
      const k = params.join(","),
        v = polys.get(k) ?? [];
      while (v.length <= i) v.push(zero);
      v[i] = c;
      polys.set(k, v);
    }
    return polys;
  });
  let g: Polynomial | undefined;
  for (const block of blocks)
    for (const p of block.values()) {
      g = g ? gcdPoly(g, p) : p;
      if (g.length === 1) return [n, d];
    }
  if (!g || g.length < 2) return [n, d];
  const divided = blocks.map((block) => {
    const parts: [number[], Rational][] = [];
    for (const [k, p] of block) {
      const { quotient, remainder } = quotientRemainder(p, g!);
      if (remainder.some((q) => q[0]))
        throw Error("Nonexact coefficient division");
      for (const [i, c] of quotient.entries())
        if (c[0]) parts.push([[i, ...(k ? k.split(",").map(Number) : [])], c]);
    }
    return new SparsePolynomial(n.ring, parts);
  });
  return [divided[0], divided[1]];
}
export function parametricWaveField(input: Formula, params: readonly string[]) {
  if (!params.length || params.includes("fieldTransverse")) return;
  const heads = new Set<string>();
  let angle: Formula | undefined;
  function scan(f: Formula): boolean {
    if (typeof f === "number") return Number.isSafeInteger(f);
    if (typeof f === "string") return params.includes(f) && f !== "I";
    if (circle.includes(f[0]) || hyper.includes(f[0])) {
      if (f.length !== 2 || (angle !== undefined && key(angle) !== key(f[1])))
        return false;
      angle = f[1];
      heads.add(f[0]);
      return true;
    }
    if (f[0] === "Power")
      return (
        f.length === 3 &&
        typeof f[2] === "number" &&
        Number.isInteger(f[2]) &&
        f[2] !== 0 &&
        Math.abs(f[2]) <= 12 &&
        scan(f[1])
      );
    return (
      (f[0] === "Negate"
        ? f.length === 2
        : f.length === 3 &&
          ["Add", "Subtract", "Multiply", "Divide"].includes(f[0])) &&
      f.slice(1).every(scan)
    );
  }
  if (!scan(input) || angle === undefined) return;
  const phase: Formula = angle,
    realHyper = hyper.includes([...heads][0]),
    waves = realHyper ? hyper : circle;
  if (![...heads].every((h) => waves.includes(h))) return;
  const field = new SparseRing(["x", ...params], "lex"),
    phasePoly = expand(field, phase);
  if (!phasePoly || phasePoly.terms.some(([e]) => e[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(phasePoly, 1));
  if (slope === undefined || slope === 0) return;
  const ring = new SparseRing(["x", "fieldTransverse", ...params], "lex"),
    y = ring.generator("x"),
    z = ring.generator("fieldTransverse"),
    unit = ring.constant(1);
  const Y = field.generator("x"),
    U = field.constant(1),
    Z = field.constant(0);
  type Chart = {
    variable: Formula;
    sin: Ratio;
    cos: Ratio;
    square: SparsePolynomial;
    jacobian: SparsePolynomial;
    odd: boolean;
  };
  const charts: Chart[] = [];
  const a: Ratio = [y, unit],
    b: Ratio = [z, unit];
  charts.push(
    {
      variable: [waves[0], phase],
      sin: a,
      cos: b,
      square: realHyper ? U.add(Y.pow(2)) : U.sub(Y.pow(2)),
      jacobian: U,
      odd: true,
    },
    {
      variable: [waves[1], phase],
      sin: b,
      cos: a,
      square: realHyper ? Y.pow(2).sub(U) : U.sub(Y.pow(2)),
      jacobian: realHyper ? U : U.scale([-1n, 1n]),
      odd: true,
    },
  );
  for (const cot of [false, true]) {
    if (
      !realHyper &&
      ![waves[cot ? 3 : 2], waves[cot ? 5 : 4]].some((h) => heads.has(h))
    )
      continue;
    if (realHyper && cot && ![waves[3], waves[5]].some((h) => heads.has(h)))
      continue;
    const sq = realHyper
      ? cot
        ? Y.pow(2).sub(U)
        : U.sub(Y.pow(2))
      : U.add(Y.pow(2));
    const inverse: Ratio = [unit, z],
      ratio: Ratio = [y, z];
    // sech²=1−tanh², csch²=coth²−1; cot' and coth' have negative signs.
    charts.push({
      variable: [waves[cot ? 3 : 2], phase],
      sin: cot ? inverse : ratio,
      cos: cot ? ratio : inverse,
      square: sq,
      jacobian: cot ? sq.scale([-1n, 1n]) : sq,
      odd: false,
    });
  }
  for (const chart of charts) {
    const guards = new Map<string, Formula>();
    const guard = (f: Formula) => {
      if (typeof f !== "number") guards.set(key(f), f);
    };
    const invert = ([p, q]: Ratio): Ratio => [q, p];
    const product = ([n, d]: Ratio, [p, q]: Ratio): Ratio => [
      n.mul(p),
      d.mul(q),
    ];
    function parse(f: Formula): Ratio {
      if (typeof f !== "object")
        return [
          typeof f === "number" ? ring.constant(f) : ring.generator(f),
          unit,
        ];
      const [h, v, w] = f,
        j = waves.indexOf(h);
      if (j >= 0) {
        if (j === 0) return chart.sin;
        if (j === 1) return chart.cos;
        if (j === 2 || j === 4) {
          if (!realHyper) guard([waves[1], phase]);
          return j === 2
            ? product(chart.sin, invert(chart.cos))
            : invert(chart.cos);
        }
        guard([waves[0], phase]);
        return j === 3
          ? product(chart.cos, invert(chart.sin))
          : invert(chart.sin);
      }
      const left = parse(v);
      if (h === "Negate") return [left[0].scale([-1n, 1n]), left[1]];
      if (h === "Power") {
        const k = w as number;
        if (k < 0) guard(v);
        const [n, d] = k < 0 ? invert(left) : left;
        return [n.pow(Math.abs(k)), d.pow(Math.abs(k))];
      }
      const right = parse(w);
      if (h === "Divide") {
        guard(w);
        return product(left, invert(right));
      }
      if (h === "Multiply") return product(left, right);
      const a = left[0].mul(right[1]),
        b = right[0].mul(left[1]);
      return [h === "Add" ? a.add(b) : a.sub(b), left[1].mul(right[1])];
    }
    function reduce(p: SparsePolynomial) {
      const out = [Z, Z];
      for (const [[i, j, ...params], c] of p.terms) {
        const term = new SparsePolynomial(field, [[[i, ...params], c]]);
        out[j % 2] = out[j % 2].add(
          term.mul(chart.square.pow(Math.floor(j / 2))),
        );
      }
      return out;
    }
    const [num, den] = parse(input).map(reduce);
    // Select a pure parity in the numerator and denominator. Avoid conjugate
    // rationalization, which can introduce poles for admissible parameters.
    if (!num.some((p) => !p.terms.length) || !den.some((p) => !p.terms.length))
      continue;
    const i = num[1].terms.length ? 1 : 0,
      j = den[1].terms.length ? 1 : 0;
    if ((i + j) % 2 !== Number(chart.odd) || !den[j].terms.length) continue;
    const [n, d] = trimCommon([
      num[i],
      den[j].mul(chart.jacobian).mul(chart.odd && j ? chart.square : U),
    ]);
    const N = polynomialFormula(n),
      D = polynomialFormula(d);
    if (N === undefined || D === undefined) continue;
    const primitive = rationalCoordinate(n, d, params);
    if (!primitive) continue;
    const pulled = at(primitive.value, chart.variable),
      moving: Formula = slope === 1 ? pulled : ["Divide", pulled, slope];
    const candidate: Formula =
      typeof slope === "number"
        ? moving
        : [
            "Which",
            ["Equal", slope, 0],
            ["Multiply", "x", input],
            "True",
            moving,
          ];
    const expected = key(candidate),
      premises = [...guards.values()].map((g, i) => ({
        id: "field-source-denominator-" + (i + 1),
        expression: mathExpression(["NotEqual", g, 0]),
      }));
    return {
      method:
        "descend a real wave differential to a parametric rational function",
      premises,
      value: (): Formula => JSON.parse(expected),
      assess(v: Formula): Verdict {
        if (key(v) !== expected)
          return {
            status: "unchecked",
            reason: "The submitted coordinate or coefficient cases differ.",
            open: ["parametric_field_derivative"],
          };
        return {
          status: "proven",
          used: premises.map((p) => p.id),
          reason:
            "Reducing the transverse square and cancelling a fixed rational polynomial gives the submitted rational differential. The coefficient identities cover every specialized degree and discriminant on the source domain. Pullback by the wave derivative and the stationary frequency branch give the original integrand.",
          artifact: {
            coordinate: chart.variable,
            transverseSquare: polynomialFormula(chart.square),
            jacobian: polynomialFormula(chart.jacobian),
            transverseJacobian: chart.odd,
            sourceNumeratorParity: i,
            sourceDenominatorParity: j,
            numerator: N,
            denominator: D,
            slope,
            coefficientProof: primitive.artifact,
            constants: "one per connected component",
          },
        };
      },
    };
  }
}
