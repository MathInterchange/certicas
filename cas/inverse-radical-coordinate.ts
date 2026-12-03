// Match the radical in the differential to the principal inverse function.
// Checking the identity in the declared polynomial ring also covers scaled
// arguments whose denominator may be negative.
import type { Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { pullCoordinate, pushCoordinate } from "./trig-substitution.ts";
import { harmonicMoments } from "./harmonic-moments.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const eq = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);
const choose = (v: Formula, z: Formula, n: Formula): Formula =>
  typeof v === "number"
    ? v === 0
      ? z
      : n
    : ["Which", ["Equal", v, 0], z, "True", n];
const root = (v: Formula): Formula => ["Sqrt", v];
const sq = (v: Formula): Formula => ["Power", v, 2];
const jacobians = new Map([
  ["Arcsin", "Cos"],
  ["Arccos", "Sin"],
  ["Arcsinh", "Cosh"],
  ["Arccosh", "Sinh"],
]);
function findInverse(v: Formula): Formula | undefined {
  if (typeof v !== "object") return;
  if (v.length === 2 && jacobians.has(v[0])) return v;
  for (const a of v.slice(1)) {
    const hit = findInverse(a);
    if (hit) return hit;
  }
}
function radicand(v: Formula) {
  if (typeof v !== "object") return;
  if (
    (v[0] === "Sqrt" && v.length === 2) ||
    (v[0] === "Power" && eq(v[2], ["Divide", 1, 2]))
  )
    return v[1];
}
export function inverseRadicalCoordinate(
  input: Formula,
  params: readonly string[],
) {
  if (
    typeof input !== "object" ||
    input.length !== 3 ||
    !["Multiply", "Divide"].includes(input[0])
  )
    return;
  const reciprocal = input[0] === "Divide",
    at = reciprocal || radicand(input[2]) !== undefined ? 2 : 1,
    D = radicand(input[at]);
  if (D === undefined) return;
  const weight = input[3 - at],
    inv = findInverse(weight);
  if (typeof inv !== "object") return;
  const coord = pullCoordinate(weight, inv);
  if (!coord) return;
  const ring = new SparseRing(["x", ...params], "lex");
  const arg = inv[1],
    fraction = typeof arg === "object" && arg[0] === "Divide";
  const den = fraction ? arg[2] : 1,
    v = expand(ring, den),
    u = expand(ring, fraction ? arg[1] : arg),
    radical = expand(ring, D);
  if (
    !u ||
    !v?.terms.length ||
    !radical ||
    u.terms.some(([e]) => e[0] > 1) ||
    v.terms.some(([e]) => e[0] > 0)
  )
    return;
  const slope = polynomialFormula(coefficientX(u, 1));
  if (slope === undefined) return;
  const hyper = inv[0] === "Arcsinh",
    cosh = inv[0] === "Arccosh",
    sign = inv[0] === "Arccos" ? -1 : 1;
  const target = hyper
    ? v.pow(2).add(u.pow(2))
    : cosh
      ? u.pow(2).sub(v.pow(2))
      : v.pow(2).sub(u.pow(2));
  if (!target.terms.length) return;
  const k = radical.quotient(target);
  if (!k || k.terms.some(([e]) => e[0] > 0)) return;
  const K = polynomialFormula(k);
  if (K === undefined) return;
  const scale = mul(root(K), den === 1 ? 1 : root(sq(den)));
  const chain = mul(sign, ["Divide", den, slope]);
  let body: Formula, evidence: unknown, powerGuard: Formula | undefined;
  if (reciprocal) {
    const powered = typeof coord === "object" && coord[0] === "Power",
      base = powered ? coord[1] : coord,
      exponent = powered ? coord[2] : 1;
    const power = expand(ring, exponent),
      affine = expand(ring, base);
    if (
      !power ||
      power.terms.some(([e]) => e.some((i) => i > 0)) ||
      !affine ||
      affine.terms.some(([e]) => e[0] > 1)
    )
      return;
    const [numerator, denominator] = power.terms[0]?.[1] ?? [0n, 1n];
    if (denominator % 2n === 0n || numerator < 0n)
      powerGuard = [
        denominator % 2n === 0n
          ? numerator < 0n
            ? "Greater"
            : "GreaterEqual"
          : "NotEqual",
        pushCoordinate(base, inv),
        0,
      ];
    const delta = polynomialFormula(power.add(ring.constant(1))),
      b = polynomialFormula(coefficientX(affine, 1));
    if (b === undefined || delta === undefined) return;
    const linear = choose(
      delta,
      ["Divide", ["Ln", sq(base)], 2],
      ["Divide", mul(base, coord), delta],
    );
    body = choose(b, mul("x", coord), ["Divide", linear, b]);
    evidence = { base, exponent, delta, slope: b };
  } else {
    const wave: Formula = [jacobians.get(inv[0])!, "x"];
    const polynomial = expand(ring, coord);
    if (polynomial && polynomial.terms.every(([e]) => e[0] <= 32)) {
      // Solve for U cos(2t)+V sin(2t), or the hyperbolic pair.
      const hyperbola = hyper || cosh,
        sigma = hyperbola ? 1n : -1n;
      let V = ring.constant(0),
        term = polynomial.scale([1n, 2n]);
      while (term.terms.length) {
        V = V.add(term);
        term = differentiateX(differentiateX(term)).scale([sigma, 4n]);
      }
      const U = differentiateX(V).scale([-sigma, 2n]);
      if (
        !differentiateX(U)
          .add(V.scale([2n, 1n]))
          .equals(polynomial) ||
        differentiateX(V).add(U.scale([sigma * 2n, 1n])).terms.length
      )
        return;
      const int = polynomialFormula(polynomial, true),
        u = polynomialFormula(U),
        v = polynomialFormula(V);
      if (int === undefined || u === undefined || v === undefined) return;
      const phase: Formula = mul(2, "x");
      const double: Formula = [
        "Add",
        mul(u, [hyperbola ? "Cosh" : "Cos", phase]),
        mul(v, [hyperbola ? "Sinh" : "Sin", phase]),
      ];
      body = [
        "Divide",
        [
          "Add",
          mul(cosh ? -1 : 1, int),
          mul(inv[0] === "Arccos" ? -1 : 1, double),
        ],
        2,
      ];
      evidence = {
        polynomial: coord,
        cosineCoefficient: u,
        sineCoefficient: v,
        doublePhase: phase,
      };
    } else {
      const plan = harmonicMoments(mul(coord, sq(wave)), params);
      if (!plan) return;
      body = plan.value();
      const checked = plan.assess(body);
      if (checked.status !== "proven" || checked.used?.length) return;
      evidence = checked.artifact;
    }
  }
  const moving = mul(
    reciprocal ? ["Divide", chain, scale] : mul(chain, scale),
    pushCoordinate(body, inv),
  );
  const result = choose(
    slope,
    mul("x", input),
    reciprocal
      ? moving
      : choose(K, 0, ["Which", ["Greater", K, 0], moving, "True", 0]),
  );
  const guards: Formula[] = [[reciprocal ? "Greater" : "GreaterEqual", D, 0]];
  if (powerGuard) guards.push(powerGuard);
  const strictCircle =
    reciprocal && !hyper && !cosh && typeof K === "number" && K > 0;
  if (!strictCircle && den !== 1) guards.push(["NotEqual", den, 0]);
  if (!hyper && !strictCircle)
    guards.push(
      cosh ? ["GreaterEqual", arg, 1] : ["LessEqual", ["Abs", arg], 1],
    );
  const premises = guards.map((g, i) => ({
    id: "principal-domain-" + (i + 1),
    expression: mathExpression(g),
  }));
  return {
    method: "integrate in the principal inverse-function coordinate",
    premises,
    value: () => structuredClone(result),
    assess(candidate: Formula): Verdict {
      if (!eq(candidate, result))
        return {
          status: "unchecked",
          reason:
            "The scaled Jacobian, principal branch or coordinate primitive differs.",
          open: ["inverse_radical_coordinate"],
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Exact polynomial division matches the radical to the squared Jacobian of the principal inverse. The square root takes the nonnegative Jacobian magnitude on that branch. Substituting its signed differential gives the verified coordinate primitive. The input domain excludes reciprocal poles. Admitted finite endpoints follow by continuity, and a stationary argument gives a constant integrand.",
        artifact: {
          inverse: inv,
          radicand: D,
          multiplier: K,
          denominator: den,
          slope,
          coordinatePrimitive: body,
          coordinateEvidence: evidence,
        },
      };
    },
  };
}
