// Rational differential fields Q(t), with a common affine phase and exact harmonics.
import {
  add,
  multiply,
  one,
  zero,
  rational,
  times,
  plus,
  parseCoefficient,
  type Polynomial,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { hermiteRational } from "./hermite-rational.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
import {
  constant,
  T,
  product,
  negative,
  sum,
  quotient,
  power,
  type Fraction,
} from "./rational-coordinate.ts";
const circle = ["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"],
  hyper = ["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", "Exp"];
const key = (f: Formula) => JSON.stringify(f);
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Divide", a, b];
const minus = (a: Formula, b: Formula): Formula =>
  key(a) === key(b) ? 0 : ["Subtract", a, b];
const addF = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const at = (f: Formula, t: Formula): Formula =>
  f === "x"
    ? t
    : typeof f !== "object"
      ? f
      : [f[0], ...f.slice(1).map((a) => at(a, t))];
const evaluateAt = (p: Rational[], x: Rational) =>
  p.reduceRight((v, c) => plus(times(v, x), c), zero);
// If R(t) is a rational function of y=2t/(1+t²), express numerator
// and denominator in the homogeneous basis (2t)^i (1+t²)^(m-i).
// Triangular elimination gives coefficients; a zero residual proves descent.
function sineCoordinate([n, d]: Fraction) {
  const degree = (Math.max(n.length, d.length) - 1) / 2;
  if (!Number.isInteger(degree) || degree > 16) return;
  const basis: Polynomial[] = [];
  for (let i = 0; i <= degree; i++) {
    let p: Polynomial = [...Array(i).fill(zero), [2n ** BigInt(i), 1n]];
    for (let k = i; k < degree; k++) p = multiply(p, [one, zero, one]);
    basis.push(p);
  }
  function recover(p: Polynomial) {
    const coefficients: Polynomial = [];
    for (const [i, column] of basis.entries()) {
      const a = times(p[i] ?? zero, rational(1n, 2n ** BigInt(i)));
      coefficients.push(a);
      if (a[0])
        p = add(
          p,
          column.map((c) => times(c, [-a[0], a[1]])),
        );
    }
    if (p.length === 1 && !p[0][0]) return add(coefficients, [zero]);
  }
  const N = recover(n),
    D = N && recover(d);
  return D && hermiteRational(N!, D);
}
export function realWaveField(
  input: Formula,
  parameters: readonly string[],
  legacyAtlas = false,
) {
  const waves: (readonly [string, ...Formula[]])[] = [];
  function scan(f: Formula): boolean {
    if (typeof f === "number") return Number.isSafeInteger(f);
    if (typeof f !== "object") return false;
    if (f.length === 2 && (circle.includes(f[0]) || hyper.includes(f[0]))) {
      waves.push(f);
      return true;
    }
    if (f[0] === "Power")
      return (
        f.length === 3 &&
        typeof f[2] === "number" &&
        Number.isInteger(f[2]) &&
        f[2] !== 0 &&
        Math.abs(f[2]) <= 16 &&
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
  if (!scan(input) || !waves.length) return;
  const circular = circle.includes(waves[0][0]),
    heads = circular ? circle : hyper;
  if (!waves.every((w) => heads.includes(w[0]))) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    angles = waves.map((w) => expand(ring, w[1]));
  if (angles.some((p) => !p || p.terms.some(([e]) => e[0] > 1))) return;
  // Use an observed base phase; integral multiples are polynomial identities in all parameters.
  let harmonics: number[] | undefined,
    base = 0;
  for (const [i, p] of angles.entries()) {
    const shifts = angles.map((q) => {
      for (let k = -12; k <= 12; k++)
        if (k && p!.scale([BigInt(k), 1n]).equals(q!)) return k;
      return 0;
    });
    if (shifts.every(Boolean)) {
      base = i;
      harmonics = shifts;
      break;
    }
  }
  if (!harmonics) return;
  const angle = waves[base][1],
    slope = polynomialFormula(coefficientX(angles[base]!, 1));
  if (slope === undefined || slope === 0) return;
  const multiple = new Map(waves.map((w, i) => [key(w), harmonics[i]])),
    guards = new Map<string, Formula>();
  const A = constant(1n),
    B = constant(2n),
    q = sum(A, power(T, 2));
  function chart(south: boolean) {
    const factor = circular ? q : product(B, T),
      sn = quotient(
        circular ? product(B, T) : sum(power(T, 2), negative(A)),
        factor,
      );
    const cs = quotient(circular ? sum(A, negative(power(T, 2))) : q, factor);
    const s = south ? negative(sn) : sn,
      c = south ? negative(cs) : cs;
    function guard(f: Formula) {
      // Both functions are everywhere positive on this real affine phase.
      if (typeof f === "object" && (f[0] === "Exp" || f[0] === "Cosh")) return;
      if (typeof f !== "number") guards.set(key(f), f);
    }
    function parse(f: Formula): Fraction {
      if (typeof f === "number") return constant(BigInt(f));
      if (typeof f !== "object") throw Error("Invalid field atom");
      const [head, u, v] = f,
        k = multiple.get(key(f));
      if (k !== undefined) {
        if (head === "Exp") return power(T, k);
        let sin = constant(0n),
          cos = A;
        for (let j = 0; j < Math.abs(k); j++) {
          const ss = product(sin, s);
          [sin, cos] = [
            sum(product(sin, c), product(cos, s)),
            sum(product(cos, c), circular ? negative(ss) : ss),
          ];
        }
        if (k < 0) sin = negative(sin);
        const j = heads.indexOf(head);
        if (j === 0) return sin;
        if (j === 1) return cos;
        if (j === 2 || j === 4) {
          if (circular) guard([heads[1], u]);
          return quotient(j === 2 ? sin : A, cos);
        }
        guard([heads[0], u]);
        return quotient(j === 3 ? cos : A, sin);
      }
      const left = parse(u);
      if (head === "Negate") return negative(left);
      if (head === "Power") {
        if ((v as number) < 0) guard(u);
        return power(left, v as number);
      }
      const right = parse(v);
      if (head === "Divide") {
        guard(v);
        return quotient(left, right);
      }
      if (head === "Multiply") return product(left, right);
      return sum(left, head === "Subtract" ? negative(right) : right);
    }
    const source = parse(input);
    const form = product(source, circular ? quotient(B, q) : quotient(A, T));
    const projected =
      circular &&
      !south &&
      !legacyAtlas &&
      harmonics!.some((k) => Math.abs(k) > 1)
        ? sineCoordinate(quotient(source, cs))
        : undefined;
    return {
      primitive: projected ? undefined : hermiteRational(...form, !legacyAtlas),
      projected,
    };
  }
  const { primitive: north, projected } = chart(false);
  if (!north && !projected) return;
  const sin: Formula = ["Sin", angle],
    cos: Formula = ["Cos", angle];
  let moving: Formula, chartData: unknown;
  if (projected) {
    moving = at(projected.value, sin);
    chartData = {
      sine: projected.artifact,
      descent:
        "homogeneous numerator and denominator identities in the half-angle field",
    };
  } else if (!north) return;
  else if (!circular) {
    moving = at(north.value, ["Exp", angle]);
    chartData = { exponential: north.artifact };
  } else {
    const t = div(sin, addF(1, cos));
    const d = north.artifact.denominator.map(parseCoefficient);
    // A proper rational primitive extends smoothly at the half-angle pole:
    // substituting t=1/v gives a regular rational function at v=0.
    if (
      north.artifact.polynomialPart.length === 1 &&
      north.artifact.logarithms.length === 0 &&
      !north.artifact.algebraicResidues
    ) {
      moving = [
        "Which",
        ["Equal", cos, -1],
        numberValue(parseCoefficient(north.artifact.polynomialPart[0])),
        "True",
        at(north.value, t),
      ];
      chartData = {
        north: north.artifact,
        seam: "regular in the reciprocal coordinate",
      };
    } else {
      const south = chart(true).primitive;
      if (!south) return;
      const e = south.artifact.denominator.map(parseCoefficient);
      // Avoid poles at the two matching points, including for fields with real algebraic poles.
      let knot = 1n;
      while (knot <= BigInt(2 * (d.length + e.length) + 1)) {
        if (
          [1n, -1n].every(
            (sign) =>
              evaluateAt(d, rational(sign, knot))[0] &&
              evaluateAt(e, rational(sign * knot))[0],
          )
        )
          break;
        knot++;
      }
      const a = numberValue(rational(1n, knot)),
        na = numberValue(rational(-1n, knot)),
        b = numberValue(rational(knot)),
        nb = numberValue(rational(-knot));
      const right = minus(at(north.value, a), at(south.value, nb)),
        left = minus(at(north.value, na), at(south.value, b));
      const drift = div(minus(right, left), mul(2, "Pi"));
      const u = div(["Negate", sin], minus(1, cos));
      const lift = (v: Formula, shift: Formula) =>
        mul(drift, minus(minus(angle, shift), mul(2, ["Arctan", v])));
      const threshold = numberValue(
        rational(2n * knot * knot, knot * knot + 1n),
      );
      moving = [
        "Which",
        ["Greater", ["Abs", addF(1, cos)], threshold],
        addF(at(north.value, t), lift(t, 0)),
        "True",
        addF(at(south.value, u), addF(right, lift(u, "Pi"))),
      ];
      chartData = {
        north: north.artifact,
        south: south.artifact,
        matchingCoordinates: [a, na],
        periodIncrement: minus(right, left),
      };
    }
  }
  const scaled = div(moving, slope),
    value: Formula =
      typeof slope === "number"
        ? scaled
        : ["Which", ["Equal", slope, 0], mul("x", input), "True", scaled];
  const expected = key(value);
  const premises = [...guards.values()].map((g, i) => ({
    id: "field-source-denominator-" + (i + 1),
    expression: mathExpression(["NotEqual", g, 0]),
  }));
  return {
    method:
      "Hermite reduction and algebraic logarithmic residues in a rational differential field",
    value: (): Formula => JSON.parse(expected),
    premises,
    assess(candidate: Formula): Verdict {
      if (key(candidate) !== expected && !legacyAtlas && projected) {
        const legacy = realWaveField(input, parameters, true);
        if (legacy && key(candidate) === key(legacy.value()))
          return legacy.assess(candidate);
      }
      if (key(candidate) !== expected)
        return {
          status: "unchecked",
          reason:
            "The submitted primitive differs from the reconstructed chart expression.",
          open: ["field_primitive_derivative"],
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The Hermite numerator identity and squarefree logarithmic derivatives integrate the pulled-back differential exactly. The coordinate chain rule gives the source on its domain. At circular chart joins the values and first derivatives agree.",
        artifact: {
          phase: angle,
          slope,
          harmonics: [...multiple],
          charts: chartData,
          constants: "one per connected component",
        },
      };
    },
  };
}
