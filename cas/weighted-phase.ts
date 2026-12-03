// Reduce P(x)W(q(x)) to polynomial multiples of W and its companion,
// plus constant multiples of their two primitives. Each wave has a companion
// whose derivative is the original wave, up to a sign and the phase slope.
import { hyperbolicPhase } from "./gaussian-phase.ts";
import { quadraticPhase } from "./quadratic-phase.ts";
import {
  differentiateX,
  coefficientX,
  expand,
  polynomialFormula,
  polynomialPrimitive,
} from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const eq = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);
function node(e: Formula, h: string): e is readonly [string, Formula, Formula] {
  return Array.isArray(e) && e[0] === h && e.length === 3;
}
function branch(
  e: Formula,
  parameter: Formula,
): e is readonly [string, Formula, Formula, Formula, Formula] {
  return (
    Array.isArray(e) &&
    e[0] === "Which" &&
    e.length === 5 &&
    e[3] === "True" &&
    eq(e[1], ["Equal", parameter, 0])
  );
}

export function weightedPhase(input: Formula, parameters: readonly string[]) {
  if (!node(input, "Multiply")) return;
  const primitive = (f: Formula) =>
    quadraticPhase(f, parameters) ?? hyperbolicPhase(f, parameters);
  const first = primitive(input[1]);
  const wave = first ?? primitive(input[2]);
  if (!wave || !wave.curvature.terms.length) return;
  const trig = first ? input[1] : input[2],
    weight = first ? input[2] : input[1];
  if (!Array.isArray(trig)) return;
  const name = trig[0] as "Sin" | "Cos" | "Sinh" | "Cosh";
  const other: Formula = [
    { Sin: "Cos", Cos: "Sin", Sinh: "Cosh", Cosh: "Sinh" }[name],
    trig[1],
  ];
  const companion = primitive(other)!;
  const hyperbolic = name === "Sinh" || name === "Cosh";
  const { curvature: a, linear: b } = wave,
    ring = a.ring;
  const p = expand(ring, weight);
  if (!p) return;
  const degree = Math.max(0, ...p.terms.map(([v]) => v[0]));
  if (degree < 1 || degree > 8) return;
  const A = polynomialFormula(a)!,
    B = polynomialFormula(b)!;
  const waveSign = name === "Cos" ? -1n : 1n,
    companionSign = name === "Sin" ? -1n : 1n,
    zero = ring.constant(0),
    x = ring.generator("x");
  const twiceA = a.scale([2n, 1n]),
    slope = twiceA.mul(x).add(b);
  const scale = (curved: boolean): Formula => [
    "Power",
    curved ? mul(2, A) : B,
    curved ? degree : degree + 1,
  ];

  function reduce(curved: boolean): Formula | undefined {
    const lead = curved ? twiceA : b,
      dq = curved ? slope : b;
    let u = zero,
      v = zero,
      r = p!,
      t = zero;
    // Clear one leading phase coefficient per reduction. This keeps all
    // polynomial arithmetic over Q and records one nonzero divisor at the end.
    for (let j = degree; j >= Number(curved); j--) {
      const monomial = x.pow(j - Number(curved));
      const du = monomial.mul(coefficientX(t, j)).scale([waveSign, 1n]);
      const dv = monomial.mul(coefficientX(r, j)).scale([companionSign, 1n]);
      u = lead.mul(u).add(du);
      v = lead.mul(v).add(dv);
      r = lead
        .mul(r)
        .sub(differentiateX(du))
        .sub(dq.mul(dv).scale([companionSign, 1n]));
      t = lead
        .mul(t)
        .sub(differentiateX(dv))
        .sub(dq.mul(du).scale([waveSign, 1n]));
    }
    const uf = polynomialFormula(u),
      vf = polynomialFormula(v),
      kf = polynomialFormula(r),
      lf = polynomialFormula(t);
    if (
      uf === undefined ||
      vf === undefined ||
      kf === undefined ||
      lf === undefined
    )
      return;
    let numerator = add(mul(uf, trig), mul(vf, other));
    if (curved)
      numerator = add(
        numerator,
        add(mul(kf, wave!.value()), mul(lf, companion.value())),
      );
    return ["Divide", numerator, scale(curved)];
  }
  function value(): Formula | undefined {
    const primitive = polynomialPrimitive(weight, parameters)?.value(),
      regular = reduce(true),
      linear = reduce(false);
    if (
      primitive === undefined ||
      regular === undefined ||
      linear === undefined
    )
      return;
    return [
      "Which",
      ["Equal", A, 0],
      ["Which", ["Equal", B, 0], mul(primitive, trig), "True", linear],
      "True",
      regular,
    ];
  }
  function verifyBranch(candidate: Formula, curved: boolean): boolean {
    if (
      !node(candidate, "Divide") ||
      !eq(candidate[2], scale(curved)) ||
      !node(candidate[1], "Add")
    )
      return false;
    let terms = candidate[1],
      k = zero,
      l = zero;
    if (curved) {
      const residual = terms[2];
      if (!node(terms[1], "Add") || !node(residual, "Add")) return false;
      const [, wk, tl] = residual;
      if (
        !node(wk, "Multiply") ||
        !node(tl, "Multiply") ||
        wave!.assess(wk[2]).status !== "proven" ||
        companion.assess(tl[2]).status !== "proven"
      )
        return false;
      const ck = expand(ring, wk[1]),
        cl = expand(ring, tl[1]);
      if (
        !ck ||
        !cl ||
        [ck, cl].some((poly) => poly.terms.some(([e]) => e[0] !== 0))
      )
        return false;
      k = ck;
      l = cl;
      terms = terms[1];
    }
    const [, uw, vt] = terms;
    if (
      !node(uw, "Multiply") ||
      !node(vt, "Multiply") ||
      !eq(uw[2], trig) ||
      !eq(vt[2], other)
    )
      return false;
    const u = expand(ring, uw[1]),
      v = expand(ring, vt[1]);
    if (!u || !v) return false;
    const dq = curved ? slope : b,
      denominator = curved ? twiceA.pow(degree) : b.pow(degree + 1);
    return (
      differentiateX(u)
        .add(dq.mul(v).scale([companionSign, 1n]))
        .add(k)
        .equals(denominator.mul(p!)) &&
      !differentiateX(v)
        .add(dq.mul(u).scale([waveSign, 1n]))
        .add(l).terms.length
    );
  }
  function assess(candidate: Formula): Verdict {
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason:
        "The weighted phase derivative has an unresolved component or parameter case.",
      open: [id],
    });
    if (!branch(candidate, A) || !branch(candidate[2], B))
      return open("coefficient_branches");
    const constant = candidate[2][2];
    if (!node(constant, "Multiply") || !eq(constant[2], trig))
      return open("constant_phase");
    const poly = expand(ring, constant[1]);
    if (!poly || !differentiateX(poly).equals(p!))
      return open("constant_phase_derivative");
    if (!verifyBranch(candidate[2][4], false))
      return open("affine_phase_derivative");
    if (!verifyBranch(candidate[4], true))
      return open("quadratic_phase_derivative");
    return {
      status: "proven",
      reason: hyperbolic
        ? "The two polynomial derivative coefficients match the input and zero after differentiating both signed Gaussian primitives and checking both degenerate branches."
        : "Differentiating the submitted polynomial amplitudes leaves exactly the input weight on its trigonometric component and zero on the companion. All Fresnel primitives and the constant and affine branches were checked separately.",
      artifact: {
        degree,
        curvature: A,
        linearCoefficient: B,
        weight: p!.toJSON(),
        wave: name,
      },
    };
  }
  return {
    value,
    assess,
    method: hyperbolic
      ? "compare both hyperbolic derivative coefficients"
      : "compare both trigonometric derivative coefficients",
  };
}

export function hyperbolicSquare(
  input: Formula,
  parameters: readonly string[],
) {
  const square = (f: Formula) =>
    node(f, "Power") &&
    f[2] === 2 &&
    Array.isArray(f[1]) &&
    f[1].length === 2 &&
    ["Sinh", "Cosh"].includes(f[1][0]);
  let f = input,
    weight: Formula = 1;
  if (node(input, "Multiply")) {
    const left = square(input[1]);
    f = left ? input[1] : input[2];
    weight = left ? input[2] : input[1];
  }
  if (!square(f) || !node(f, "Power") || !Array.isArray(f[1])) return;
  const polynomial = polynomialPrimitive(weight, parameters);
  if (!polynomial) return;
  const doubled: Formula = ["Cosh", mul(2, f[1][1])],
    op = f[1][0] === "Sinh" ? "Subtract" : "Add";
  const doubledPrimitive =
    weight === 1
      ? hyperbolicPhase(doubled, parameters)
      : weightedPhase(mul(weight, doubled), parameters);
  if (!doubledPrimitive) return;
  function value(): Formula | undefined {
    const v = doubledPrimitive!.value(),
      p = polynomial!.value();
    if (v !== undefined && p !== undefined) return ["Divide", [op, v, p], 2];
  }
  function assess(candidate: Formula): Verdict {
    if (
      !node(candidate, "Divide") ||
      candidate[2] !== 2 ||
      !node(candidate[1], op)
    )
      return {
        status: "unchecked",
        reason:
          "The candidate lacks a checked hyperbolic double-angle decomposition.",
        open: ["double_angle_decomposition"],
      };
    const h = doubledPrimitive!.assess(candidate[1][1]),
      p = polynomial!.assess(candidate[1][2]);
    if (h.status !== "proven" || p.status !== "proven")
      return {
        status: "unchecked",
        reason:
          "At least one component of the double-angle derivative remains open.",
        open: ["double_angle_component_derivatives"],
      };
    return {
      status: "proven",
      reason:
        "The checked derivatives of the doubled phase and the polynomial weight combine by the real hyperbolic double-angle identity.",
      artifact: {
        operation: op,
        hyperbolic: h.artifact,
        polynomial: p.artifact,
      },
    };
  }
  return {
    value,
    assess,
    method: "verify the hyperbolic double-angle reduction",
  };
}
