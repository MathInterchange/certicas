// Laurent polynomials in the sine and cosine of a common affine angle.
import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  coefficientX,
  differentiateAxis,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import { type Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const equal = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const circular = ["Sin", "Cos", "Csc", "Sec", "Cot", "Tan"];
const hyperbolic = ["Sinh", "Cosh", "Csch", "Sech", "Coth", "Tanh"];
const slots = [
  "sineSlot",
  "cosineSlot",
  "cscSlot",
  "secSlot",
  "angleSlot",
  "logSineSlot",
  "logCosineSlot",
  "logCscSlot",
  "logSecSlot",
];
const squareLog = (u: Formula): Formula => [
  "Divide",
  ["Ln", ["Power", u, 2]],
  2,
];

export function trigLaurent(
  input: Formula,
  parameters: readonly string[],
  requirePole = false,
) {
  function first(f: Formula): Formula | undefined {
    if (typeof f !== "object") return;
    if (
      f.length === 2 &&
      (circular.includes(f[0]) || hyperbolic.includes(f[0]))
    )
      return f;
    for (const a of f.slice(1)) {
      const w = first(a);
      if (w !== undefined) return w;
    }
  }
  const wave = first(input);
  if (typeof wave !== "object" || parameters.some((p) => slots.includes(p)))
    return;
  const angle = wave[1],
    hyper = hyperbolic.includes(wave[0]),
    heads = hyper ? hyperbolic : circular;
  // c² + e s² = 1, s′ = c, c′ = −e s.
  const e = hyper ? -1 : 1,
    orientation = [BigInt(e), 1n] as const;
  const phaseRing = new SparseRing(["x", ...parameters], "lex"),
    affine = expand(phaseRing, angle);
  if (!affine || affine.terms.some(([e]) => e[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(affine, 1));
  if (slope === undefined || slope === 0) return;
  const ring = new SparseRing([...slots, ...parameters], "lex");
  const [s, c, u, v, t, ls, lc, lu, lv] = slots.map((name) =>
    ring.generator(name),
  );
  const unit = ring.constant(1),
    zero = ring.constant(0);
  const sine: Formula = [heads[0], angle],
    cosine: Formula = [heads[1], angle];
  const atoms: Formula[] = [
    sine,
    cosine,
    ["Divide", 1, sine],
    ["Divide", 1, cosine],
    angle,
    squareLog(sine),
    squareLog(cosine),
    squareLog(["Divide", sine, ["Add", 1, cosine]]),
    hyper ? ["Arctan", sine] : squareLog(["Divide", ["Add", 1, sine], cosine]),
  ];
  // Every log argument is nonzero on the same components as its reciprocal wave.
  const poles = new Set<number>();
  const wavePowers = [
    [1, 0],
    [0, 1],
    [-1, 0],
    [0, -1],
    [-1, 1],
    [1, -1],
  ];
  function encode(f: Formula, candidate: boolean): Formula | undefined {
    function pole(axis: number) {
      if (!candidate) poles.add(axis);
      return poles.has(axis) || (hyper && axis === 1);
    }
    if (candidate) {
      for (let i = 4; i < atoms.length; i++)
        if (equal(f, atoms[i])) {
          if (i > 4 && !pole((i - 5) % 2)) return;
          return slots[i];
        }
    }
    if (typeof f === "number") return f;
    if (typeof f === "string") return parameters.includes(f) ? f : undefined;
    const [op, a, b] = f;
    const exponent = op === "Power" && typeof b === "number" ? b : 1;
    const wave = op === "Power" ? a : f;
    if (
      typeof wave === "object" &&
      wave.length === 2 &&
      heads.includes(wave[0]) &&
      equal(wave[1], angle!)
    ) {
      if (
        op === "Power" &&
        (f.length !== 3 ||
          typeof b !== "number" ||
          !Number.isInteger(b) ||
          !b ||
          Math.abs(b) > 32)
      )
        return;
      const [i, j] = wavePowers[heads.indexOf(wave[0])];
      if ((i < 0 && !pole(0)) || (j < 0 && !pole(1))) return;
      const pair = [i * exponent, j * exponent];
      let product: Formula = 1;
      for (const [axis, e] of pair.entries()) {
        if (!e) continue;
        if (e < 0 && !pole(axis)) return;
        const name = slots[axis + Number(e < 0) * 2];
        const factor: Formula =
          Math.abs(e) === 1 ? name : ["Power", name, Math.abs(e)];
        product = product === 1 ? factor : ["Multiply", product, factor];
      }
      return product;
    }
    if (
      op === "Divide" &&
      f.length === 3 &&
      typeof b === "object" &&
      b.length === 2 &&
      heads.includes(b[0])
    ) {
      const numerator = encode(a, candidate),
        reciprocal = encode(["Power", b, -1], candidate);
      if (numerator !== undefined && reciprocal !== undefined)
        return ["Multiply", numerator, reciprocal];
      return;
    }
    if (
      !["Power", "Negate", "Add", "Subtract", "Multiply", "Divide"].includes(op)
    )
      return;
    const args: Formula[] = [];
    for (const child of f.slice(1)) {
      const expr = encode(child, candidate);
      if (expr === undefined) return;
      args.push(expr);
    }
    return [op, ...args];
  }
  const encoded = encode(input, false),
    source = encoded === undefined ? undefined : expand(ring, encoded);
  if (
    !source ||
    (requirePole && !poles.size) ||
    (!poles.size && !source.terms.some(([e]) => e.slice(0, 4).some(Boolean))) ||
    source.terms.some(([e]) => e.slice(0, 4).reduce((a, b) => a + b, 0) > 24)
  )
    return;
  const signedPower = (axis: number, k: number) =>
    [s, c, u, v][axis + (k < 0 ? 2 : 0)].pow(Math.abs(k));
  const cache = new Map<string, SparsePolynomial>();
  function integral(i: number, j: number): SparsePolynomial {
    const key = i + "," + j,
      known = cache.get(key);
    if (known) return known;
    let q: SparsePolynomial;
    const fraction = (a: number, b: number) => rational(BigInt(a), BigInt(b));
    if (i < 0 && j < 0)
      q = integral(i + 2, j)
        .scale(orientation)
        .add(integral(i, j + 2));
    else if (i >= 2 && j < 0)
      q = integral(i - 2, j)
        .sub(integral(i - 2, j + 2))
        .scale(orientation);
    else if (j >= 2 && i < 0)
      q = integral(i, j - 2).sub(integral(i + 2, j - 2).scale(orientation));
    else if (i === 1)
      q =
        j === -1
          ? lc.scale(fraction(-e, 1))
          : signedPower(1, j + 1).scale(fraction(-e, j + 1));
    else if (j === 1)
      q = i === -1 ? ls : signedPower(0, i + 1).scale(fraction(1, i + 1));
    else if (i === -1) q = lu;
    else if (j === -1) q = lv;
    else if (i <= -2)
      q = signedPower(0, i + 1)
        .mul(c)
        .scale(fraction(1, i + 1))
        .add(integral(i + 2, 0).scale(fraction(e * (i + 2), i + 1)));
    else if (j <= -2)
      q = signedPower(1, j + 1)
        .mul(s)
        .scale(fraction(-1, j + 1))
        .add(integral(0, j + 2).scale(fraction(j + 2, j + 1)));
    else if (i >= 2)
      q = integral(i - 2, j)
        .scale(fraction(e * (i - 1), i + j))
        .sub(
          s
            .pow(i - 1)
            .mul(c.pow(j + 1))
            .scale(fraction(e, i + j)),
        );
    else if (j >= 2)
      q = integral(0, j - 2)
        .scale(fraction(j - 1, j))
        .add(s.mul(c.pow(j - 1)).scale(fraction(1, j)));
    else q = t;
    cache.set(key, q);
    return q;
  }
  const flat: Formula = ["Equal", slope, 0],
    stationary: Formula = ["Multiply", "x", input];
  function value(): Formula | undefined {
    let q = zero;
    for (const [e, k] of source!.terms) {
      const coeff = new SparsePolynomial(ring, [
        [e.map((n, i) => (i < slots.length ? 0 : n)), k],
      ]);
      q = q.add(coeff.mul(integral(e[0] - e[2], e[1] - e[3])));
    }
    const result = polynomialFormula(q);
    if (result === undefined) return;
    function render(f: Formula): Formula {
      if (typeof f === "string" && slots.includes(f))
        return atoms[slots.indexOf(f)];
      return typeof f !== "object" ? f : [f[0], ...f.slice(1).map(render)];
    }
    const moving: Formula = ["Divide", render(result), slope!];
    return typeof slope === "number"
      ? moving
      : ["Which", flat, stationary, "True", moving];
  }
  const premises = [...poles]
    .filter((axis) => !hyper || axis === 0)
    .sort()
    .map((axis) => ({
      id: hyper
        ? "sinh-nonzero"
        : axis === 0
          ? "sine-nonzero"
          : "cosine-nonzero",
      expression: mathExpression(["NotEqual", atoms[axis], 0]),
    }));
  function assess(candidate: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted expression still has an open domain or angular derivative identity.",
      open: ["laurent_trigonometric_derivative"],
    };
    let moving = candidate;
    if (typeof slope !== "number") {
      if (
        typeof moving !== "object" ||
        moving[0] !== "Which" ||
        moving.length !== 5 ||
        !equal(moving[1], flat) ||
        !equal(moving[2], stationary) ||
        moving[3] !== "True"
      )
        return open;
      moving = moving[4];
    }
    const numerator =
      typeof moving === "object" &&
      moving.length === 3 &&
      moving[0] === "Divide" &&
      equal(moving[2], slope!)
        ? moving[1]
        : typeof slope === "number"
          ? (["Multiply", slope, moving] as Formula)
          : undefined;
    if (numerator === undefined) return open;
    const expr = encode(numerator, true),
      q = expr === undefined ? undefined : expand(ring, expr);
    if (!q) return open;
    const d = [
      c,
      s.scale([-BigInt(e), 1n]),
      c.mul(u.pow(2)).scale([-1n, 1n]),
      s.mul(v.pow(2)).scale(orientation),
      unit,
      c.mul(u),
      s.mul(v).scale([-BigInt(e), 1n]),
      u,
      v,
    ];
    const residual = d
      .reduce((p, dv, i) => p.add(differentiateAxis(q, i).mul(dv)), zero)
      .sub(source!);
    let sinDen = 0,
      cosDen = 0;
    for (const [e] of residual.terms) {
      sinDen = Math.max(sinDen, e[2] - e[0]);
      cosDen = Math.max(cosDen, e[3] - e[1]);
    }
    const cleared = new SparsePolynomial(
      ring,
      residual.terms.map(([e, k]) => [
        [e[0] - e[2] + sinDen, e[1] - e[3] + cosDen, 0, 0, ...e.slice(4)],
        k,
      ]),
    );
    const quotient = cleared.quotient(
      s.pow(2).scale(orientation).add(c.pow(2)).sub(unit),
    );
    if (!quotient) return open;
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      reason: hyper
        ? "Differentiation and clearing the original poles give a multiple of cosh²−sinh²−1. The hyperbolic cosine is positive for every real phase. The zero-slope branch integrates a constant."
        : "Differentiation in the affine angle and clearing the original sine and cosine poles give a multiple of the unit-circle identity. The stationary branch integrates the original constant on its domain.",
      artifact: {
        phase: angle!,
        slope: slope!,
        sineDenominatorDegree: sinDen,
        cosineDenominatorDegree: cosDen,
        ...(hyper
          ? { hyperbolaQuotient: quotient.toJSON() }
          : { circleQuotient: quotient.toJSON() }),
      },
    };
  }
  return {
    method: hyper
      ? "reduction of Laurent powers of hyperbolic sine and cosine"
      : "reduction of Laurent powers of sine and cosine",
    value,
    assess,
    premises,
  };
}
