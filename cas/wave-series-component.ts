// Expand real powers of rational trigonometric factors uniformly on a
// regular segment. Each outer term is integrated as a finite polynomial
// in the independent variable, sine and cosine.
import type { Formula } from "./logarithmic.ts";
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  coefficientX,
  differentiateAxis,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { pushCoordinate } from "./trig-substitution.ts";
import { realContext } from "./mathjson.ts";
import { momentExpression } from "./moment-expression.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";
type F = Formula;
const add = (a: F, b: F): F => (a === 0 ? b : b === 0 ? a : ["Add", a, b]);
const mul = (a: F, b: F): F => (a === 1 ? b : b === 1 ? a : ["Multiply", a, b]);
const sub = (a: F, b: F): F => ["Subtract", a, b],
  div = (a: F, b: F): F => ["Divide", a, b],
  pow = (a: F, b: F): F => ["Power", a, b];
const monomial = (base: F, k: F): F => [
  "Which",
  ["Equal", k, 0],
  1,
  "True",
  pow(base, k),
];
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const sum = (body: F, k: string, hi: F): F => [
  "Sum",
  body,
  ["Limits", k, 0, hi],
];
const node = (v: F, h: string, arity: number): v is readonly [string, ...F[]] =>
  typeof v === "object" && v[0] === h && v.length === arity + 1;
const waveHeads = ["Sin", "Cos", "Tan", "Cot", "Sec", "Csc"];
const hyperbolicHeads = ["Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"];
function firstWave(v: F, heads = waveHeads): F | undefined {
  if (typeof v !== "object") return;
  if (heads.includes(v[0]) && v.length === 2) return v;
  for (const a of v.slice(1)) {
    const w = firstWave(a, heads);
    if (w) return w;
  }
}
type Fraction = { num: SparsePolynomial; den: SparsePolynomial };
function waveProduct(
  input: F,
  parameters: readonly string[],
  anchor: string | number,
  geometry: "circular" | "hyperbolic",
  charts: "weighted" | "regular" | "joined",
) {
  if (
    typeof anchor === "number"
      ? !Number.isSafeInteger(anchor)
      : anchor === "x" || JSON.stringify(input).includes(JSON.stringify(anchor))
  )
    return;
  if (
    parameters.some((name) =>
      ["Pi", "True", "Reals", "PositiveInfinity", "ImaginaryUnit"].includes(
        name,
      ),
    )
  )
    return;
  const hyperbolic = geometry === "hyperbolic";
  const heads = hyperbolic ? hyperbolicHeads : waveHeads;
  const [sine, cosine, tangent, cotangent, secant, cosecant] = heads;
  const w = firstWave(input, heads);
  if (typeof w !== "object") return;
  const phase = w[1],
    R = new SparseRing(["x", ...parameters], "lex"),
    phasePoly = expand(R, phase);
  if (!phasePoly || phasePoly.terms.some(([e]) => e[0] > 1)) return;
  const speed = polynomialFormula(coefficientX(phasePoly, 1));
  if (speed === undefined) return;
  const occupied = new Set([...parameters, anchor, "x"]);
  const fresh = (base: string) => {
    let name = base;
    while (occupied.has(name)) name += "A";
    occupied.add(name);
    return name;
  };
  const axes = ["waveTime", "waveSine", "waveCosine"].map(fresh);
  const ring = new SparseRing([...axes, ...parameters], "lex"),
    one = ring.constant(1);
  const [T, S, C] = axes.map((v) => ring.generator(v));
  const fraction = (num: SparsePolynomial, den = one): Fraction => ({
    num,
    den,
  });
  const waves: Record<string, Fraction> = {
    [sine]: fraction(S),
    [cosine]: fraction(C),
    [tangent]: fraction(S, C),
    [cotangent]: fraction(C, S),
    [secant]: fraction(one, C),
    [cosecant]: fraction(one, S),
  };
  function read(v: F): Fraction | undefined {
    if (typeof v !== "object") {
      if (v === "x") return fraction(T);
      const a = expand(ring, v);
      return a && fraction(a);
    }
    if (Object.hasOwn(waves, v[0]))
      return v.length === 2 && same(v[1], phase) ? waves[v[0]] : undefined;
    const h = v[0];
    if (
      !["Negate", "Power", "Add", "Subtract", "Multiply", "Divide"].includes(
        h,
      ) ||
      v.length !== (h === "Negate" ? 2 : 3)
    )
      return;
    const l = read(v[1]);
    if (!l) return;
    if (h === "Negate") return fraction(l.num.scale([-1n, 1n]), l.den);
    if (h === "Power") {
      const k = v[2];
      if (typeof k !== "number" || !Number.isInteger(k) || Math.abs(k) > 12)
        return;
      return k < 0
        ? fraction(l.den.pow(-k), l.num.pow(-k))
        : fraction(l.num.pow(k), l.den.pow(k));
    }
    const r = read(v[2]);
    if (!r) return;
    if (h === "Multiply") return fraction(l.num.mul(r.num), l.den.mul(r.den));
    if (h === "Divide") return fraction(l.num.mul(r.den), l.den.mul(r.num));
    const b = r.num.mul(l.den),
      a = l.num.mul(r.den);
    return fraction(h === "Add" ? a.add(b) : a.sub(b), l.den.mul(r.den));
  }
  const polyAt = (v: F, point: F): F => {
    if (typeof v === "string") {
      const i = axes.indexOf(v);
      return i < 0
        ? v
        : ([
            point,
            [sine, pushCoordinate(phase, point)],
            [cosine, pushCoordinate(phase, point)],
          ][i] as F);
    }
    return typeof v === "object"
      ? [v[0], ...v.slice(1).map((a) => polyAt(a, point))]
      : v;
  };
  const formalPoint = fresh("wavePoint"),
    cutTests: F[] = [];
  const radius: F = ["Max", 1, ["Abs", anchor], ["Abs", "x"]];
  const degree: F[] = [0, 0, 0];
  let prefactor: F = 1,
    polynomial: F = 1,
    weighted = false,
    waveRadical = false;
  const orders: { index: string; order: F }[] = [];
  function append(B: SparsePolynomial, order: F) {
    const expr = polynomialFormula(B);
    if (expr === undefined || !B.terms.length) return false;
    const max = axes.map((_, j) => Math.max(...B.terms.map(([e]) => e[j])));
    if (max.every((d) => !d)) return true;
    const index = fresh("waveOrder");
    let bound: F = 0;
    for (const [powers, c] of B.terms) {
      const coefficient = polynomialFormula(
        new SparsePolynomial(ring, [
          [powers.map((d, i) => (i < 3 ? 0 : d)), c],
        ]),
      );
      if (coefficient === undefined) return false;
      bound = add(
        bound,
        mul(["Abs", coefficient], powers[0] ? pow(radius, powers[0]) : 1),
      );
    }
    const base = polyAt(expr, anchor);
    cutTests.push(["NotEqual", polyAt(expr, formalPoint), 0]);
    // K=M/|B(h)|, so B(t)/B(h)=K(1-U(t)) with 0<=U<1.
    prefactor = mul(prefactor, pow(div(bound, ["Abs", base]), order));
    const sign: F = ["Which", ["Greater", base, 0], 1, "True", -1];
    polynomial = mul(
      polynomial,
      monomial(sub(1, div(mul(sign, expr), bound)), index),
    );
    max.forEach((d, i) => {
      if (d) degree[i] = add(degree[i], mul(d, index));
    });
    orders.push({ index, order });
    return true;
  }
  const factors: {
    fraction: Fraction;
    base: F;
    exponent: F;
    inverse: boolean;
    original: F;
  }[] = [];
  function admit(v: F, inverse: boolean): boolean {
    if (node(v, "Multiply", 2))
      return admit(v[1], inverse) && admit(v[2], inverse);
    if (node(v, "Divide", 2))
      return admit(v[1], inverse) && admit(v[2], !inverse);
    if (node(v, "Power", 2) && v[2] === -1) return admit(v[1], !inverse);
    const powered = node(v, "Power", 2),
      root = node(v, "Sqrt", 1);
    const base = powered || root ? v[1] : v,
      exponent: F = powered ? v[2] : root ? div(1, 2) : 1;
    const power = expand(R, exponent);
    if (!power || power.terms.some(([e]) => e[0])) return false;
    if (
      firstWave(base, heads) &&
      (root || power.terms.some(([, c]) => c[1] !== 1n))
    )
      waveRadical = true;
    const f = read(base);
    if (!f || !f.den.terms.length) return false;
    factors.push({ fraction: f, base, exponent, inverse, original: v });
    if (powered && typeof exponent === "string" && !firstWave(base, heads)) {
      const linear = expand(R, base);
      if (
        linear?.terms.some(([e]) => e[0] === 1) &&
        linear.terms.every(([e]) => e[0] <= 1)
      )
        weighted = true;
    }
    if (
      typeof exponent === "number" &&
      Number.isSafeInteger(exponent) &&
      Math.abs(exponent) <= 12
    ) {
      const signed = inverse ? -exponent : exponent;
      if (signed === 0) return true;
      const numerator = signed > 0 ? f.num : f.den,
        denominator = signed > 0 ? f.den : f.num;
      const magnitude = Math.abs(signed),
        top = polynomialFormula(numerator),
        bottom = polynomialFormula(denominator);
      if (
        top === undefined ||
        bottom === undefined ||
        !denominator.terms.length
      )
        return false;
      polynomial = mul(polynomial, magnitude === 1 ? top : pow(top, magnitude));
      axes.forEach((_, i) => {
        const d = Math.max(0, ...numerator.terms.map(([e]) => e[i]));
        if (d) degree[i] = add(degree[i], magnitude * d);
      });
      if (!denominator.equals(one))
        prefactor = mul(prefactor, pow(polyAt(bottom, anchor), -magnitude));
      return append(denominator, -magnitude);
    }
    const at = pushCoordinate(v, anchor);
    prefactor = mul(prefactor, inverse ? div(1, at) : at);
    const order = inverse ? (["Negate", exponent] as F) : exponent;
    return append(f.num, order) && append(f.den, ["Negate", order]);
  }
  if (
    !admit(input, false) ||
    (charts === "weighted" &&
      !hyperbolic &&
      (!(weighted || waveRadical) || !orders.length))
  )
    return;
  // Split f=P V. P is rational in x,sin,cos. V is the product of
  // principal powers and V'/V is single-valued and rational in the same field.
  function transport() {
    const cuts = new Map<string, F>(),
      sourceCuts = new Map<string, F>(),
      branches: F[] = [];
    const physical = (v: SparsePolynomial): F => {
      const form = polynomialFormula(v);
      if (form === undefined)
        throw new RangeError(
          "Wave coefficient exceeds the representation budget",
        );
      return polyAt(form, "x");
    };
    function guard(v: F, source: F = v) {
      if (v !== 1) cuts.set(JSON.stringify(v), v);
      if (source !== 1) sourceCuts.set(JSON.stringify(source), source);
    }
    function sourceDivisor(v: F) {
      const divisor = read(v);
      if (divisor) guard(physical(divisor.num));
      else if (node(v, "Multiply", 2) || node(v, "Divide", 2)) {
        sourceDivisor(v[1]);
        sourceDivisor(v[2]);
      } else if (node(v, "Sqrt", 1) || node(v, "Power", 2)) {
        sourceDivisor(v[1]);
      }
    }
    function sourcePoles(v: F) {
      if (typeof v !== "object") return;
      if ([tangent, secant].includes(v[0])) guard([cosine, v[1]]);
      if ([cotangent, cosecant].includes(v[0])) guard([sine, v[1]]);
      if (
        v[0] === "Divide" ||
        (v[0] === "Power" && typeof v[2] === "number" && v[2] < 0)
      ) {
        sourceDivisor(v[v[0] === "Divide" ? 2 : 1]);
      }
      v.slice(1).forEach(sourcePoles);
    }
    sourcePoles(input);
    let P: F = 1,
      initial: F = 1,
      rate: F = 0;
    for (const {
      fraction: { num, den },
      base,
      exponent,
      inverse,
      original,
    } of factors) {
      guard(physical(den));
      const order = inverse ? (["Negate", exponent] as F) : exponent;
      if (typeof exponent === "number" && Number.isInteger(exponent)) {
        const k = inverse ? -exponent : exponent;
        if (k < 0) guard(physical(num));
        P = mul(P, k === 0 ? 1 : k === 1 ? base : pow(base, k));
        continue;
      }
      // A positive integral power is analytic at its numerator zeros. Put it
      // in P so that V'/V cannot introduce a pole or a new constant there.
      const specialize = !inverse && typeof exponent === "string";
      const onInteger = (yes: F, otherwise: F): F =>
        specialize
          ? ["IfPositiveInteger", exponent, yes, otherwise]
          : otherwise;
      const numerator = physical(num);
      const chartCut = onInteger(1, numerator);
      // A positive real power tends to zero from both sides of a real zero,
      // including when the principal power on one side has a complex phase.
      const sourceCut: F =
        inverse || charts === "regular"
          ? chartCut
          : numerator === 1
            ? 1
            : ["IfPositive", exponent, 1, numerator];
      guard(chartCut, sourceCut);
      if (specialize) P = mul(P, onInteger(original, 1));
      branches.push(["List", base, exponent]);
      initial = mul(
        initial,
        onInteger(1, inverse ? div(1, original) : original),
      );
      for (const [v, sign] of [
        [num, 1],
        [den, -1],
      ] as const) {
        const dz = physical(differentiateAxis(v, 0));
        const wave = physical(
          differentiateAxis(v, 1)
            .mul(C)
            .add(
              differentiateAxis(v, 2)
                .mul(S)
                .scale([hyperbolic ? 1n : -1n, 1n]),
            ),
        );
        if (dz === 0 && wave === 0) continue;
        const derivative = add(dz, wave === 0 ? 0 : mul(speed!, wave));
        rate = add(
          rate,
          onInteger(
            0,
            mul(
              sign === 1 ? order : ["Negate", order],
              div(derivative, physical(v)),
            ),
          ),
        );
      }
    }
    const poles: F = ["List", ...cuts.values()],
      principal: F = ["List", ...branches];
    const boundaries: F = ["List", ...sourceCuts.values()];
    const joined = !same(poles, boundaries);
    const domain: F = joined
      ? ["ComponentWaveChart", phase, poles, principal, boundaries, "x"]
      : ["RegularWaveChart", phase, poles, principal, "x"];
    // The operator denotes the convergent Taylor solution of the two triangular
    // equations. Its kernel and terminal multiplier are explicit expressions.
    const value: F = [
      "TaylorTransport",
      phase,
      poles,
      principal,
      P,
      rate,
      initial,
      "x",
      ...(joined ? [boundaries] : []),
    ];
    return {
      method: "Taylor coefficients of the wave differential system",
      complexVariable: true,
      premises: [
        { id: "regular-wave-chart", expression: momentExpression(domain) },
      ],
      value: () => structuredClone(value),
      assess: (candidate: F): Verdict =>
        same(candidate, value)
          ? {
              status: "proven",
              used: ["regular-wave-chart"],
              reason:
                "Logarithmic differentiation gives V′=R V for the factors retained in V. With V initialized at the target, convolution and division by k+1 give the convergent Taylor coefficients of G′=P V. Recentring preserves these identities. " +
                (joined
                  ? "Every admitted numerator zero has positive order and finite source factors. Matching the finite one-sided primitive limits fixes one constant on the real component; by continuity the real derivative at the join is the input. "
                  : "The regular real cell fixes the anchor and hence one integration constant. ") +
                "On each open complex chart the terminal normalization selects the principal derivative.",
              artifact: {
                amplitude: P,
                logarithmicDerivative: rate,
                terminal: initial,
                anchor:
                  "midpoint of bounded real component, one unit from its finite end on a half-line, zero on the whole line",
                ...(joined
                  ? {
                      realComponentBoundaries: boundaries,
                      connection:
                        "match the one-sided limits of the local primitives at every admitted zero",
                    }
                  : {}),
              },
            }
          : {
              status: "unchecked",
              open: ["wave_series_coefficients"],
              reason:
                "The submitted differential-system coefficients or terminal value differ.",
            },
    };
  }

  return {
    transport,
    fresh,
    phase,
    speed,
    axes,
    polynomial,
    orders,
    degree,
    prefactor,
    formalPoint,
    cutTests,
  };
}

export function waveTransport(
  input: F,
  parameters: readonly string[],
  geometry: "circular" | "hyperbolic" = "circular",
  charts: boolean | "joined" = false,
) {
  return waveProduct(
    input,
    parameters,
    0,
    geometry,
    charts === "joined" ? "joined" : charts ? "regular" : "weighted",
  )?.transport();
}

export function waveSeriesComponent(
  input: F,
  parameters: readonly string[],
  anchor: string | number,
) {
  const study = waveProduct(input, parameters, anchor, "circular", "weighted");
  if (!study) return;
  const {
    fresh,
    phase,
    speed,
    axes,
    polynomial,
    orders,
    degree,
    prefactor,
    formalPoint,
    cutTests,
  } = study;
  const [i, j, k, r, s, l] = [
    "timeDegree",
    "sineDegree",
    "cosineDegree",
    "sineIndex",
    "cosineIndex",
    "partsIndex",
  ].map(fresh);
  const frequency = sub(add(j, k), mul(2, add(r, s)));
  const angle = sub(mul(frequency, phase), div(mul(j, "Pi"), 2)),
    velocity = mul(frequency, speed);
  const step = div(
    mul(
      mul(pow(-1, l), mul(["Binomial", i, l], ["Factorial", l])),
      mul(monomial("x", sub(i, l)), [
        "Cos",
        sub(angle, div(mul(add(l, 1), "Pi"), 2)),
      ]),
    ),
    pow(velocity, add(l, 1)),
  );
  const harmonic: F = [
    "Which",
    ["Equal", velocity, 0],
    div(mul(pow("x", add(i, 1)), ["Cos", angle]), add(i, 1)),
    "True",
    sum(step, l, i),
  ];
  const fourier = div(
    mul(pow(-1, r), mul(["Binomial", j, r], ["Binomial", k, s])),
    pow(2, add(j, k)),
  );
  const integral = sum(
    sum(mul(fourier, sub(harmonic, pushCoordinate(harmonic, anchor))), s, k),
    r,
    j,
  );
  const indices = [i, j, k],
    coefficient = axes.reduce(
      (v, axis, j): F => ["Coefficient", v, axis, indices[j]],
      polynomial,
    );
  let series = mul(coefficient, integral);
  for (let a = 2; a >= 0; a--) series = sum(series, indices[a], degree[a]);
  for (const { order, index } of [...orders].reverse())
    series = sum(
      mul(mul(pow(-1, index), ["Binomial", order, index]), series),
      index,
      typeof order === "number" && Number.isSafeInteger(order) && order >= 0
        ? order
        : "PositiveInfinity",
    );
  const proposed = mul(prefactor, series);
  const interval: F = ["Interval", ["Min", anchor, "x"], ["Max", anchor, "x"]];
  const guards = [
    {
      id: "regular-wave-segment",
      condition: [
        "ForAll",
        ["Element", formalPoint, interval],
        [
          "And",
          ["Element", pushCoordinate(input, formalPoint), "Reals"],
          ...cutTests,
        ],
      ] as F,
    },
  ];
  const method =
    "binomial expansion on a regular interval and tabular Fourier moments";
  function assess(candidate: F): Verdict {
    if (!same(candidate, proposed))
      return {
        status: "unchecked",
        reason:
          "The submitted series differs in its coefficients, harmonic moments or anchor.",
        open: ["weighted_fourier_series"],
      };
    return {
      status: "proven",
      used: guards.map((g) => g.id),
      reason:
        "Each normalized polynomial stays in one sign interval. Its binomial series converges absolutely and uniformly on the compact segment because the expansion argument lies in [0,1). Each outer term is a finite polynomial. Coefficient extraction, the finite sine/cosine expansion and tabular integration give its exact definite integral. Uniform convergence permits termwise integration; the fundamental theorem differentiates the resulting anchored sum.",
      artifact: {
        anchor,
        phase,
        speed,
        formalVariables: axes,
        orders,
        degreeBounds: degree,
        normalization:
          "sum of absolute monomial bounds on the integration segment",
      },
    };
  }
  async function result(
    candidate: F,
    raw: unknown,
    receipt: Receipt,
    integers: readonly string[] = [],
  ) {
    const { variables, dictionaries } = realContext(
      ["x", ...parameters],
      integers,
    );
    return {
      value: candidate,
      trace: await makeTrace(
        momentExpression(input),
        momentExpression(candidate),
        raw,
        receipt,
        "integrate",
        "derivative_equals_input",
        assess(candidate),
        method,
        variables,
        dictionaries,
        "x",
        guards.map((g) => ({
          id: g.id,
          expression: momentExpression(g.condition),
        })),
      ),
    };
  }
  return {
    method,
    guards,
    result,
    value: () => structuredClone(proposed),
    assess,
  };
}
