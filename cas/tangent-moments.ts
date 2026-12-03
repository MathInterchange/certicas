// A real affine tangent or cotangent parametrizes each pole-free interval.
// Its rational Jacobian has two conjugate poles away from the integration line.
import { type Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { pullCoordinate, pushCoordinate } from "./trig-substitution.ts";
import { trigLaurent } from "./trig-laurent.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const op = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : op("Add", a, b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : op("Multiply", a, b);
const power = (a: Formula, k: number): Formula =>
  k === 0 ? 1 : k === 1 ? a : op("Power", a, k);
const div = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : op("Divide", a, b);
const neg = (a: Formula): Formula => ["Negate", a];
const branch = (test: Formula, yes: Formula, no: Formula): Formula => [
  "Which",
  test,
  yes,
  "True",
  no,
];
function findWave(f: Formula): readonly [string, ...Formula[]] | undefined {
  if (typeof f !== "object") return;
  if (f.length === 2 && ["Tan", "Cot", "Tanh", "Coth"].includes(f[0])) return f;
  for (const a of f.slice(1)) {
    const v = findWave(a);
    if (v) return v;
  }
}
function factors(f: Formula): Formula[] {
  return typeof f === "object" && f[0] === "Multiply" && f.length === 3
    ? [...factors(f[1]), ...factors(f[2])]
    : [f];
}
function weight(f: Formula) {
  const inv =
    typeof f === "object" && f[0] === "Divide" && f.length === 3 && f[1] === 1;
  const w = inv ? f[2] : f;
  if (
    typeof w === "object" &&
    ((w[0] === "Power" && w.length === 3) ||
      (w[0] === "Sqrt" && w.length === 2))
  ) {
    const exponent = w[0] === "Sqrt" ? div(1, 2) : w[2];
    return { base: w[1], exponent: inv ? neg(exponent) : exponent };
  }
  if (inv) return { base: w, exponent: -1 };
}
export function tangentMoments(input: Formula, parameters: readonly string[]) {
  const wave = findWave(input);
  if (
    !wave ||
    parameters.some((p) => ["ImaginaryUnit", "True", "Integers"].includes(p))
  )
    return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    X = ring.generator("x");
  const phase = expand(ring, wave[1]),
    reduced = pullCoordinate(input, wave);
  if (!phase || phase.terms.some(([e]) => e[0] > 1) || reduced === undefined)
    return;
  const slope = polynomialFormula(coefficientX(phase, 1));
  if (slope === undefined || slope === 0) return;
  const fs =
    typeof reduced === "object" &&
    reduced[0] === "Divide" &&
    reduced.length === 3
      ? [...factors(reduced[1]), div(1, reduced[2])]
      : factors(reduced);
  for (const [idx, f] of fs.entries()) {
    const W = weight(f);
    if (!W) continue;
    const base = expand(ring, W.base),
      m = expand(ring, W.exponent);
    if (!base || !m || m.terms.some(([e]) => e[0])) continue;
    const ks = new Set(base.terms.map(([e]) => e[0]));
    let offset = coefficientX(base, 0),
      B = coefficientX(base, 1),
      effective = W.exponent;
    let u = pushCoordinate(W.base, wave);
    if ([...ks].some((k) => k > 1)) {
      if (ks.size !== 1) continue;
      // Retain (c t^h)^m exactly on both real rays. Its degree in t is hm.
      effective = mul([...ks][0], effective);
      offset = ring.constant(0);
      B = ring.constant(1);
      u = wave;
    }
    const a = polynomialFormula(offset),
      b = polynomialFormula(B);
    if (a === undefined || b === undefined || b === 0) continue;
    const P = fs.filter((_, i) => i !== idx).reduce(mul, 1 as Formula),
      poly = expand(ring, P);
    if (!poly || !poly.terms.length) continue;
    const D = poly.terms[0][0][0];
    if (D > 10) continue;
    const restored = P === 1 ? 1 : pushCoordinate(P, wave);
    const flatPlan = D ? trigLaurent(restored, parameters) : undefined;
    const flat = flatPlan?.value() ?? (!D ? mul("x", restored) : undefined);
    if (flat === undefined) continue;
    let translated = ring.constant(0);
    for (let i = 0; i <= D; i++)
      translated = translated.add(
        coefficientX(poly, i)
          .mul(X.sub(offset).pow(i))
          .mul(B.pow(D - i)),
      );
    const Wraw = pushCoordinate(f, wave);
    if (
      (wave[0] === "Tanh" || wave[0] === "Coth") &&
      D === 0 &&
      effective === -1 &&
      m.equals(ring.constant(-1)) &&
      ks.has(1)
    ) {
      // h=a C+b S (or a S+b C). In either case a h-b h' is
      // (a²-b²) times the numerator after clearing the wave denominator.
      const theta = wave[1],
        tanh = wave[0] === "Tanh";
      const den = op("Subtract", power(a, 2), power(b, 2));
      const h = add(
        mul(a, [tanh ? "Cosh" : "Sinh", theta]),
        mul(b, [tanh ? "Sinh" : "Cosh", theta]),
      );
      const logarithm = div(["Ln", power(h, 2)], 2);
      const generic = div(
        op("Subtract", mul(a, theta), mul(b, logarithm)),
        mul(slope, den),
      );
      const exceptional = (k: number) =>
        div(
          add(theta, div(mul(tanh ? 1 : -1, ["Exp", mul(k, theta)]), k)),
          mul(2, mul(slope, a)),
        );
      const special = branch(
        op("Equal", a, 0),
        mul("x", Wraw),
        branch(op("Equal", a, b), exceptional(-2), exceptional(2)),
      );
      const value = branch(
        op("Equal", slope, 0),
        mul("x", input),
        mul(restored, branch(op("Equal", den, 0), special, generic)),
      );
      const expected = JSON.stringify(value);
      const premises = tanh
        ? []
        : [
            {
              id: "sinh-nonzero",
              expression: mathExpression(op("NotEqual", ["Sinh", theta], 0)),
            },
          ];
      return {
        method:
          "integrate a reciprocal hyperbolic wave by logarithmic differentiation",
        premises,
        value: (): Formula => JSON.parse(expected),
        assess(v: Formula): Verdict {
          if (JSON.stringify(v) !== expected)
            return {
              status: "unchecked",
              open: ["hyperbolic_reciprocal_derivative"],
              reason:
                "The submitted logarithmic or exceptional branch differs.",
            };
          return {
            status: "proven",
            used: premises.map((p) => p.id),
            artifact: { wave, clearedDenominator: h, determinant: den },
            reason:
              "Differentiation uses a h − b h′ = (a²−b²) times the cleared numerator. At b=±a, h is a single exponential and its reciprocal integrates directly. The original pole and stationary angle are retained.",
          };
        },
      };
    }
    let j = "j";
    while (parameters.includes(j)) j += "j";
    const hyperbolic = wave[0] === "Tanh" || wave[0] === "Coth";
    const ib = hyperbolic ? b : mul("ImaginaryUnit", b);
    const plus = add(a, ib),
      minus = op("Subtract", a, ib);
    const moments: { k: number; d: Formula; coefficient: Formula }[] = [];
    let total: Formula = 0;
    for (let k = 0; k <= D; k++) {
      const c = polynomialFormula(coefficientX(translated, k));
      if (c === undefined) return;
      if (c === 0) continue;
      const d = add(k + 1, effective),
        s = neg(d);
      function pole(zeta: Formula, side: number): Formula {
        const z = div(u, zeta),
          scale = div(mul(mul(u, Wraw), power(u, k)), zeta);
        const regular = neg(
          div(mul(scale, ["Hypergeometric2F1", 1, d, add(d, 1), z]), d),
        );
        const logs = op(
          "Subtract",
          ["Ln", op("Subtract", 1, z)],
          div(["Ln", power(u, 2)], 2),
        );
        const correction: Formula = [
          "Sum",
          div(op("Power", div(zeta, u), j), j),
          ["Limits", j, 1, s],
        ];
        const singular = mul(
          mul(scale, branch(op("Equal", s, 0), 1, op("Power", z, s))),
          add(logs, correction),
        );
        const interior = branch(
          ["Element", d, "Integers"],
          branch(op("GreaterEqual", 0, d), singular, regular),
          regular,
        );
        if (!hyperbolic) return interior;
        const degree = add(k, effective),
          amplitude = mul(Wraw, power(u, k));
        const logAbs = (v: Formula) => div(["Ln", power(v, 2)], 2);
        // z>1 is a separate real interval. Integrate the convergent
        // reciprocal series there; tanh and coth never reach t=±1.
        const reflected = neg(degree);
        const outerGauss = div(
          mul(amplitude, [
            "Hypergeometric2F1",
            1,
            reflected,
            add(1, reflected),
            div(zeta, u),
          ]),
          degree,
        );
        const polyLog = mul(
          mul(
            amplitude,
            branch(
              op("Equal", degree, 0),
              1,
              op("Power", div(zeta, u), degree),
            ),
          ),
          add(logAbs(op("Subtract", 1, z)), [
            "Sum",
            div(op("Power", z, j), j),
            ["Limits", j, 1, degree],
          ]),
        );
        const exterior = branch(
          ["Element", degree, "Integers"],
          branch(op("GreaterEqual", degree, 0), polyLog, outerGauss),
          outerGauss,
        );
        const poleAtZero = mul(
          amplitude,
          branch(op("Equal", degree, 0), logAbs(u), div(1, degree)),
        );
        const sideOfPole =
          wave![0] === "Tanh"
            ? -side
            : branch(op("GreaterEqual", ["Re", wave![1]], 0), 1, -1);
        const useExterior = op(
          "GreaterEqual",
          mul(sideOfPole, mul(b!, zeta)),
          0,
        );
        return branch(
          op("Equal", zeta, 0),
          poleAtZero,
          branch(useExterior, exterior, interior),
        );
      }
      total = add(
        total,
        mul(c, op("Subtract", pole(plus, 1), pole(minus, -1))),
      );
      moments.push({ k, d, coefficient: c });
    }
    const orientation = wave[0] === "Tan" ? 1 : -1;
    const moving = div(
      mul(orientation, total),
      mul(hyperbolic ? 2 : mul(2, "ImaginaryUnit"), mul(slope, power(b, D))),
    );
    const value = branch(
      op("Equal", slope, 0),
      mul("x", input),
      branch(op("Equal", b, 0), mul(Wraw, flat), moving),
    );
    const axis = wave[0] === "Tan" ? "Cos" : "Sin";
    const premises =
      wave[0] === "Tanh"
        ? []
        : wave[0] === "Coth"
          ? [
              {
                id: "sinh-nonzero",
                expression: mathExpression(
                  op("NotEqual", ["Sinh", wave[1]], 0),
                ),
              },
            ]
          : [
              {
                id: axis === "Cos" ? "cosine-nonzero" : "sine-nonzero",
                expression: mathExpression(op("NotEqual", [axis, wave[1]], 0)),
              },
            ];
    const expected = JSON.stringify(value);
    function assess(v: Formula): Verdict {
      // Check the polynomial change of coordinate by composing back over the
      // parameter ring. This also covers coefficient cancellations at specialization.
      let back = ring.constant(0);
      for (let k = 0; k <= D; k++)
        back = back.add(
          coefficientX(translated, k).mul(offset.add(B.mul(X)).pow(k)),
        );
      if (
        JSON.stringify(v) !== expected ||
        !back.equals(poly!.mul(B.pow(D))) ||
        (flatPlan && flatPlan.assess(flat!).status !== "proven")
      )
        return {
          status: "unchecked",
          open: ["tangent_gauss_moments"],
          reason:
            "The submitted pair of pole moments, coefficient transformation or stationary branch is unresolved.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason: hyperbolic
          ? "The signed hyperbolic Jacobian factors at t=±1, outside the range on each source interval. Interior and reciprocal Gauss series verify the derivative on their respective sides, with finite sums at integer resonances. A pole at coordinate zero reduces to a single monomial moment or its logarithmic limit."
          : "The tangent coordinate has signed Jacobian 1/(1+t²). The conjugate poles of the translated denominator miss the real line. The Gauss coefficients obey (d+j)c_j=d; continuation along either nonreal ray preserves the derivative. For nonpositive integer d the finite reciprocal powers and logarithms differentiate by telescoping. At an admitted weight zero the regular moment has the derivative given by its leading term.",
        artifact: {
          wave,
          coordinate: u,
          weight: Wraw,
          degree: effective,
          poles: [plus, minus],
          moments,
          orientation,
          translatedPolynomial: translated.toJSON(),
        },
      };
    }
    return {
      method: hyperbolic
        ? "hyperbolic tangent substitution with real pole moments"
        : "real tangent substitution with conjugate Gauss moments",
      value: (): Formula => JSON.parse(expected),
      premises,
      assess,
    };
  }
}
