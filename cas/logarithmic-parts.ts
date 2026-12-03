// Integration by parts in one logarithm. The power is lowered only when its
// coefficient has a rational primitive, or an affine logarithmic derivative
// permits choosing an integration constant to cancel its pole.
import { type Formula as F, polynomial, numberValue } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import {
  hermiteRational,
  normalizeFraction,
  polynomialDerivative,
  subtractPolynomial,
} from "./hermite-rational.ts";
import {
  multiply,
  one,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const node = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const add = (a: F, b: F): F => (a === 0 ? b : b === 0 ? a : ["Add", a, b]);
const sub = (a: F, b: F): F => (b === 0 ? a : ["Subtract", a, b]);
const mul = (a: F, b: F): F =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const div = (a: F, b: F): F => (b === 1 ? a : ["Divide", a, b]);
const pow = (a: F, k: number): F =>
  k === 0 ? 1 : k === 1 ? a : ["Power", a, k];
const ln = (a: F): F => ["Ln", a];
const logAbs = (a: F): F => div(ln(pow(a, 2)), 2);
const whenZero = (a: F, yes: F, no: F): F =>
  typeof a === "number"
    ? a === 0
      ? yes
      : no
    : ["Which", ["Equal", a, 0], yes, "True", no];
const hasX = (a: F): boolean =>
  typeof a === "object" ? a.slice(1).some(hasX) : a === "x";
type Fraction = [Polynomial, Polynomial];
function rationalForm(f: F): Fraction | undefined {
  const p = polynomial(f);
  if (p) return [p, [one]];
  if (!node(f, "Divide", 2) && !node(f, "Multiply", 2)) return;
  const a = rationalForm(f[1]),
    b = rationalForm(f[2]);
  if (!a || !b) return;
  return f[0] === "Multiply"
    ? normalizeFraction(multiply(a[0], b[0]), multiply(a[1], b[1]))
    : normalizeFraction(multiply(a[0], b[1]), multiply(a[1], b[0]));
}
function rationalParts(weight: F, U: F, k: number) {
  const u = rationalForm(U),
    r = rationalForm(weight);
  if (!u || !r) return;
  const [a, b] = u;
  const rate = normalizeFraction(
    subtractPolynomial(
      multiply(polynomialDerivative(a), b),
      multiply(a, polynomialDerivative(b)),
    ),
    multiply(a, b),
  );
  const reductions: unknown[] = [];
  function reduce(pair: Fraction, n: number): F | undefined {
    const primitive = hermiteRational(...pair);
    if (!primitive) return;
    reductions.push(primitive.artifact);
    if (!n) return primitive.value;
    const V = rationalForm(primitive.value);
    if (!V) return;
    const remainder = reduce(
      normalizeFraction(multiply(V[0], rate[0]), multiply(V[1], rate[1])),
      n - 1,
    );
    if (remainder !== undefined)
      return sub(mul(primitive.value, pow(ln(U), n)), mul(n, remainder));
  }
  const value = reduce(r, k);
  if (value !== undefined) return { value, reductions };
}

export function logarithmicParts(input: F, parameters: readonly string[]) {
  const logs = new Map<string, F>();
  function visit(v: F) {
    if (typeof v !== "object") return;
    if (node(v, "Ln", 1) && hasX(v[1])) logs.set(JSON.stringify(v), v[1]);
    v.slice(1).forEach(visit);
  }
  visit(input);
  if (logs.size !== 1) return;
  const [encoded, U] = [...logs.entries()][0];
  const L = ln(U),
    guards = new Map<string, F>();
  function guard(f: F) {
    guards.set(JSON.stringify(f), f);
  }
  guard(["Greater", U, 0]);
  const ring = new SparseRing(["x", ...parameters], "lex");
  const factors: { base: F; offset: F; slope: F; order: F }[] = [];
  function logarithmicDerivative(f: F, order: F): boolean {
    if (!hasX(f)) return expand(ring, f) !== undefined;
    if (node(f, "Multiply", 2) || node(f, "Divide", 2))
      return (
        logarithmicDerivative(f[1], order) &&
        logarithmicDerivative(f[2], f[0] === "Divide" ? mul(-1, order) : order)
      );
    if (node(f, "Power", 2) && !hasX(f[2]) && expand(ring, f[2])) {
      if (!Number.isSafeInteger(f[2])) guard(["Greater", f[1], 0]);
      return logarithmicDerivative(f[1], mul(order, f[2]));
    }
    const p = expand(ring, f);
    if (!p || p.terms.some(([[i]]) => i > 1)) return false;
    const offset = polynomialFormula(coefficientX(p, 0)),
      slope = polynomialFormula(coefficientX(p, 1));
    if (offset === undefined || slope === undefined) return false;
    if (slope !== 0) factors.push({ base: f, offset, slope, order });
    return true;
  }
  function logarithmicSubstitution() {
    // When T(x) L'(x) is a nonzero constant in x, the whole rational
    // multiplier is the differential of L up to an exact parameter scale.
    let top: F, bottom: F;
    if (node(input, "Divide", 2)) [top, bottom] = [input[1], input[2]];
    else if (node(input, "Multiply", 2)) {
      const inverse = [input[1], input[2]].find(
        (v) => node(v, "Power", 2) && v[2] === -1,
      );
      if (!inverse || !node(inverse, "Power", 2)) return;
      bottom = inverse[1];
      top = same(input[1], inverse) ? input[2] : input[1];
    } else return;
    const denominator = expand(ring, bottom);
    if (!denominator) return;
    let rateNum = ring.constant(0),
      rateDen = ring.constant(1);
    for (const { order, slope, base } of factors) {
      const residue = expand(ring, mul(order, slope)),
        q = expand(ring, base);
      if (!residue || !q) return;
      rateNum = rateNum.mul(q).add(rateDen.mul(residue));
      rateDen = rateDen.mul(q);
    }
    const product = rateNum.mul(denominator);
    if (!product.terms.length || !rateDen.terms.length) return;
    const degree = rateDen.terms[0][0][0],
      a = coefficientX(product, degree),
      b = coefficientX(rateDen, degree);
    if (!a.terms.length || !product.mul(b).equals(rateDen.mul(a))) return;
    const numerator = polynomialFormula(b),
      divisor = polynomialFormula(a);
    if (numerator === undefined || divisor === undefined) return;
    let variable = "logCoordinate";
    while (parameters.includes(variable)) variable += "A";
    const field = new SparseRing([variable, ...parameters], "lex");
    const names = new Map(parameters.map((v) => [JSON.stringify(v), v as F]));
    names.set(encoded, variable);
    const p = expand(field, renameAtoms(top, names));
    if (!p) return;
    let moment: F = 0;
    for (const [[k, ...ps], c] of p.terms) {
      let coefficient: F = numberValue(c);
      ps.forEach((v, i) => {
        if (v) coefficient = mul(coefficient, pow(parameters[i], v));
      });
      moment = add(moment, mul(coefficient, div(pow(L, k + 1), k + 1)));
    }
    guard(["NotEqual", bottom, 0]);
    if (typeof divisor !== "number") guard(["NotEqual", divisor, 0]);
    if (typeof numerator !== "number") guard(["NotEqual", numerator, 0]);
    return {
      value: mul(div(numerator, divisor), moment),
      reductions: [
        {
          logarithmicDerivative: factors,
          substitution: L,
          weightDenominator: bottom,
          constantNumerator: divisor,
          constantDenominator: numerator,
        },
      ],
    };
  }
  function simplePole() {
    // At a pole distinct from the log divisors the nonzero log coefficient has
    // a residue that no rational derivative or multiple of U'/U can supply.
    let numerator: F, denominator: F;
    if (node(input, "Divide", 2))
      [numerator, denominator] = [input[1], input[2]];
    else if (node(input, "Multiply", 2)) {
      const inverse = [input[1], input[2]].find(
        (v) => node(v, "Power", 2) && v[2] === -1,
      );
      if (!inverse || !node(inverse, "Power", 2)) return;
      denominator = inverse[1];
      numerator = same(input[1], inverse) ? input[2] : input[1];
    } else return;
    const den = expand(ring, denominator);
    if (!den || den.terms.some(([[i]]) => i > 1)) return;
    const h = polynomialFormula(coefficientX(den, 1)),
      d = polynomialFormula(coefficientX(den, 0));
    if (!h || d === undefined) return;
    let B: F = 1,
      term = numerator;
    if (node(numerator, "Add", 2)) {
      const constant = numerator
        .slice(1)
        .find((v) => !hasX(v) && expand(ring, v));
      if (constant === undefined) return;
      term = same(constant, numerator[1]) ? numerator[2] : numerator[1];
    }
    if (!same(term, L)) {
      if (!node(term, "Multiply", 2)) return;
      B = same(term[1], L) ? term[2] : same(term[2], L) ? term[1] : 0;
      if (!B || hasX(B) || !expand(ring, B)) return;
    }
    const distinct: F[] = [h, B, denominator];
    const lambda = logAbs(denominator);
    let correction: F = 0;
    for (const [i, { offset, slope, order }] of factors.entries()) {
      const det = sub(mul(h, offset), mul(d, slope));
      distinct.push(slope, order);
      for (const q of factors.slice(0, i))
        distinct.push(sub(mul(q.slope, offset), mul(slope, q.offset)));
      const z = div(mul(mul(-1, slope), denominator), det);
      const complement = sub(1, z);
      const ell = logAbs(complement);
      // The reflection formula on z>1 is used up to a component constant.
      const dilog: F = [
        "Which",
        ["Greater", ["Re", z], 1],
        sub(mul(-1, mul(ln(z), ln(sub(z, 1)))), ["PolyLog", 2, complement]),
        "True",
        ["PolyLog", 2, z],
      ];
      const determinant = expand(ring, det);
      if (!determinant) return;
      const moment = whenZero(
        determinant.terms.length ? det : 0,
        div(pow(lambda, 2), 2),
        add(mul(ell, lambda), dilog),
      );
      correction = add(correction, mul(order, moment));
    }
    const nonzero: F[] = [];
    for (const q of distinct) {
      const pol = expand(ring, q);
      if (!pol?.terms.length) return;
      if (pol.terms.some(([e]) => e.some(Boolean)))
        nonzero.push(["NotEqual", q, 0]);
    }
    for (const q of nonzero) guard(q);
    return {
      value: div(sub(mul(numerator, lambda), mul(B, correction)), h),
      reductions: [
        {
          logarithmicDerivative: factors,
          denominator,
          logCoefficient: B,
          nonElementary:
            "On a branch with a log divisor distinct from T, the polynomial part would require A′ + 2c U′/U = B/T for rational A and constant c. A rational derivative has zero simple residues. At that other divisor the nonzero residue of U′/U forces c=0, impossible at T. Logarithmic derivatives contribute degree at most zero in L, and the same residue excludes higher polynomial degree. A divisor proportional to T contributes the elementary half-square of log|T|.",
        },
      ],
    };
  }
  const elementary = () => {
    if (parameters.length) return;
    let weight: F = 1,
      power: F = input;
    if (node(input, "Multiply", 2)) {
      [weight, power] = JSON.stringify(input[1]).includes(encoded)
        ? [input[2], input[1]]
        : [input[1], input[2]];
    } else if (node(input, "Divide", 2)) {
      weight = div(1, input[2]);
      power = input[1];
    }
    const k = same(power, L)
      ? 1
      : node(power, "Power", 2) && same(power[1], L)
        ? power[2]
        : undefined;
    if (typeof k !== "number" || !Number.isInteger(k) || k < 1 || k > 8) return;
    const result = rationalParts(weight, U, k);
    if (result) {
      // Domain follows the literal weight before cancellations.
      const holes = (v: F) => {
        if (typeof v !== "object") return;
        if (node(v, "Divide", 2) && hasX(v[2])) guard(["NotEqual", v[2], 0]);
        v.slice(1).forEach(holes);
      };
      holes(weight);
    }
    return result;
  };
  let computed = elementary();
  if (!computed) {
    if (!logarithmicDerivative(U, 1) || !factors.length) return;
    for (const factor of factors) {
      if (!guards.has(JSON.stringify(["Greater", factor.base, 0])))
        guard(["NotEqual", factor.base, 0]);
    }
    const pole = logarithmicSubstitution() ?? simplePole();
    if (pole) computed = pole;
  }
  if (!computed) {
    let symbol = "logCoordinate";
    while (parameters.includes(symbol)) symbol += "A";
    const field = new SparseRing(["x", symbol, ...parameters], "lex");
    const atoms = new Map(
      ["x", ...parameters].map((name) => [JSON.stringify(name), name as F]),
    );
    atoms.set(encoded, symbol);
    const p = expand(field, renameAtoms(input, atoms));
    if (
      !p ||
      p.terms.some(
        ([[i, k]]) => i > 8 || k > 5 || (k > 1 && factors.length !== 1),
      )
    )
      return;
    let result: F = 0;
    for (const [[i, k, ...ps], q] of p.terms) {
      let coefficient: F = numberValue(q);
      ps.forEach((v, j) => {
        if (v) coefficient = mul(coefficient, pow(parameters[j], v));
      });
      const plain = div(pow("x", i + 1), i + 1);
      let moment: F = plain;
      if (k === 1) {
        moment = mul(plain, L);
        for (const { base, offset, slope, order } of factors) {
          const root = div(mul(-1, offset), slope);
          let quotient: F = 0;
          for (let j = 0; j <= i; j++)
            quotient = add(
              quotient,
              mul(pow(root, j), div(pow("x", i + 1 - j), i + 1 - j)),
            );
          const correction = div(
            mul(order, add(quotient, mul(pow(root, i + 1), logAbs(base)))),
            i + 1,
          );
          moment = sub(moment, whenZero(slope, 0, correction));
        }
      } else if (k > 1) {
        const { offset, slope, order } = factors[0],
          root = div(mul(-1, offset), slope);
        function centered(i: number, k: number): F {
          if (!k) return div(pow("x", i + 1), i + 1);
          let tail: F = 0;
          for (let j = 0; j <= i; j++)
            tail = add(tail, mul(pow(root, j), centered(i - j, k - 1)));
          return div(
            sub(
              mul(sub(pow("x", i + 1), pow(root, i + 1)), pow(L, k)),
              mul(mul(k, order), tail),
            ),
            i + 1,
          );
        }
        moment = whenZero(slope, mul(plain, pow(L, k)), centered(i, k));
      }
      result = add(result, mul(coefficient, moment));
    }
    computed = {
      value: result,
      reductions: [
        { logarithmicDerivative: factors, monomials: p.toJSON().terms },
      ],
    };
  }
  const { value, reductions } = computed;
  const premises = [...guards.values()].map((f, i) => ({
    id: i ? "logarithmic-domain-" + i : "log-positive",
    expression: mathExpression(f),
  }));
  return {
    method:
      "integrate by parts in the logarithm and reduce the rational differential",
    value: () => value,
    premises,
    assess(candidate: F): Verdict {
      if (!same(candidate, value))
        return {
          status: "unchecked",
          reason:
            "The submitted boundary term and rational remainder do not match the reduction.",
          open: ["logarithmic_parts_derivative"],
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Each integration by parts lowers the logarithm degree. The rational reduction verifies its coefficient identities. For an affine factor with root r, division of x^(i+1)−r^(i+1) by x−r gives the finite geometric polynomial. A zero slope contributes no logarithmic derivative. For a distinct simple pole the dilogarithm derivative is −log(1−z)/z on its chart. Reflection at z>1 gives −log|1−z|/z on the real component. The product derivative cancels the integration-by-parts remainder.",
        artifact: { reductions },
      };
    },
  };
}
