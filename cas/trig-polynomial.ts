// Polynomial amplitudes in sine and cosine of one real affine phase.
import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import { mathExpression, latex } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function mapFormula(
  f: Formula,
  replace: (f: Formula) => Formula | undefined,
): Formula {
  const v = replace(f);
  return v !== undefined
    ? v
    : typeof f === "object"
      ? [f[0], ...f.slice(1).map((a) => mapFormula(a, replace))]
      : f;
}

export function trigPolynomial(input: Formula, parameters: readonly string[]) {
  if (
    typeof input !== "object" ||
    !["Power", "Multiply", "Subtract", "Add"].includes(input[0])
  )
    return;
  // Any different phase or free integration variable fails polynomial expansion.
  function firstWave(f: Formula): readonly [string, ...Formula[]] | undefined {
    if (typeof f !== "object") return;
    if (f.length === 2 && ["Tan", "Cot", "Sin", "Cos"].includes(f[0])) return f;
    for (const child of f.slice(1)) {
      const found = firstWave(child);
      if (found !== undefined) return found;
    }
  }
  const wave = firstWave(input);
  if (!wave) return;
  const angle = wave[1],
    tangent = wave[0] === "Tan" || wave[0] === "Cot";
  if (!tangent && !parameters.length) return;
  const slots = tangent
    ? ["angleSlot", "tanSlot", "cotSlot", "logCosSlot", "logSinSlot"]
    : ["angleSlot", "sineSlot", "cosineSlot"];
  if (parameters.some((p) => slots.includes(p))) return;
  const angleRing = new SparseRing(["x", ...parameters], "lex");
  const normalized = mapFormula(angle, (f) =>
    Array.isArray(f) &&
    f.length === 3 &&
    f[0] === "Power" &&
    Number.isSafeInteger(f[1]) &&
    f[1] !== 0 &&
    f[2] === -1
      ? ["Divide", 1, f[1]]
      : undefined,
  );
  const affine = expand(angleRing, normalized);
  if (!affine || affine.terms.some(([e]) => e[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(affine, 1));
  if (slope === undefined || slope === 0) return;
  const ring = new SparseRing([...slots, ...parameters], "lex");
  const [t, s, c, logCos, logSin] = slots.map((v) => ring.generator(v)),
    unit = ring.constant(1);
  const sin: Formula = ["Sin", angle],
    cos: Formula = ["Cos", angle];
  const expressions: Formula[] = tangent
    ? [
        angle,
        ["Tan", angle],
        ["Cot", angle],
        ["Ln", ["Abs", cos]],
        ["Ln", ["Abs", sin]],
      ]
    : [angle, sin, cos];
  function occurs(f: Formula, target: Formula): boolean {
    return (
      same(f, target) ||
      (typeof f === "object" &&
        f.slice(1).some((child) => occurs(child, target)))
    );
  }
  const logSquares: Formula[] = [cos, sin].map((w) => ["Ln", ["Power", w, 2]]);
  const hasTan = tangent && occurs(input, expressions[1]),
    hasCot = tangent && occurs(input, expressions[2]);
  const poles = [...(hasTan ? [cos] : []), ...(hasCot ? [sin] : [])];
  const premises = poles.map((g) => ({
    id: g[0] === "Cos" ? "cosine-nonzero" : "sine-nonzero",
    expression: {
      ...mathExpression(["NotEqual", g, 0]),
      latex: latex(g) + "\\ne 0",
    },
  }));
  const encode = (f: Formula, candidate: boolean) => {
    // Internal variables can only enter via these replacements.
    function usesSlot(v: Formula): boolean {
      return typeof v === "object"
        ? v.slice(1).some(usesSlot)
        : slots.some((s) => s === v);
    }
    if (usesSlot(f)) return;
    return expand(
      ring,
      mapFormula(f, (g) => {
        if (tangent && candidate) {
          const log = logSquares.findIndex((e) => same(e, g));
          if (log >= 0 && (log === 0 ? hasTan : hasCot))
            return ["Multiply", 2, slots[3 + log]];
        }
        const i = expressions.findIndex((e, i) => {
          if (!candidate && (i === 0 || i > 2)) return false;
          if (
            tangent &&
            (((i === 1 || i === 3) && !hasTan) ||
              ((i === 2 || i === 4) && !hasCot))
          )
            return false;
          return same(e, g);
        });
        return i < 0 ? undefined : slots[i];
      }),
    );
  };
  const p = encode(input, false);
  if (
    !p ||
    !p.terms.some(([v]) => v[1] + v[2] > 0) ||
    p.terms.some(([v]) => v[1] + v[2] > 16)
  )
    return;
  function monomialPrimitive(n: number, m: number): SparsePolynomial {
    if (n === 1) return c.pow(m + 1).scale(rational(-1n, BigInt(m + 1)));
    if (m === 1) return s.pow(n + 1).scale(rational(1n, BigInt(n + 1)));
    if (!n && !m) return t;
    const total = BigInt(n + m);
    if (n >= 2)
      return monomialPrimitive(n - 2, m)
        .scale(rational(BigInt(n - 1), total))
        .sub(
          s
            .pow(n - 1)
            .mul(c.pow(m + 1))
            .scale(rational(1n, total)),
        );
    return monomialPrimitive(0, m - 2)
      .scale(rational(BigInt(m - 1), total))
      .add(s.mul(c.pow(m - 1)).scale(rational(1n, total)));
  }
  function tangentPrimitive(n: number, m: number): SparsePolynomial {
    const k = Math.abs(n - m),
      positive = n > m;
    if (!k) return t;
    if (k === 1) return positive ? logCos.scale([-1n, 1n]) : logSin;
    const basis = positive ? s : c;
    return basis
      .pow(k - 1)
      .scale(rational(positive ? 1n : -1n, BigInt(k - 1)))
      .sub(tangentPrimitive(positive ? k - 2 : 0, positive ? 0 : k - 2));
  }
  const flat: Formula = ["Equal", slope, 0],
    stationary: Formula = ["Multiply", "x", input];
  function value(): Formula | undefined {
    let sum = ring.constant(0);
    for (const [powers, coefficient] of p!.terms) {
      const [, n, m] = powers;
      const a = new SparsePolynomial(ring, [
        [[...slots.map(() => 0), ...powers.slice(slots.length)], coefficient],
      ]);
      sum = sum.add(
        a.mul(tangent ? tangentPrimitive(n, m) : monomialPrimitive(n, m)),
      );
    }
    const numerator = polynomialFormula(sum);
    if (numerator === undefined) return;
    const rendered = mapFormula(numerator, (g) => {
      if (typeof g !== "string") return;
      const i = slots.indexOf(g);
      // log(w²)/2 equals log|w| on the real pole-free components and
      // admits a local analytic continuation around a regular complex point.
      return tangent && i >= 3
        ? ["Divide", logSquares[i - 3], 2]
        : expressions[i];
    });
    const moving: Formula = ["Divide", rendered, slope!];
    return typeof slope === "number"
      ? moving
      : ["Which", flat, stationary, "True", moving];
  }
  function assess(candidate: Formula): Verdict {
    const unresolved: Verdict = {
      status: "unchecked",
      reason:
        "The submitted primitive has an open slope branch or derivative identity.",
      open: ["trigonometric_polynomial_derivative"],
    };
    let moving = candidate;
    if (typeof slope !== "number") {
      if (
        !Array.isArray(candidate) ||
        candidate.length !== 5 ||
        candidate[0] !== "Which" ||
        !same(candidate[1], flat) ||
        !same(candidate[2], stationary) ||
        candidate[3] !== "True"
      )
        return unresolved;
      moving = candidate[4];
    }
    let numerator: Formula;
    if (
      Array.isArray(moving) &&
      moving.length === 3 &&
      moving[0] === "Divide" &&
      same(moving[2], slope!)
    )
      numerator = moving[1];
    else if (typeof slope === "number") numerator = ["Multiply", slope, moving];
    else return unresolved;
    const q = encode(numerator, true);
    if (!q) return unresolved;
    // Derivatives of the angle, the two waves, and (in the tangent chart)
    // log|cos| and log|sin| on the declared pole-free components.
    const minus = (v: SparsePolynomial) => v.scale([-1n, 1n]);
    const derivatives = tangent
      ? [unit, unit.add(s.pow(2)), minus(unit.add(c.pow(2))), minus(s), c]
      : [unit, c, minus(s)];

    let derivative = ring.constant(0);
    for (const [powers, k] of q.terms) {
      for (const [i, multiplier] of derivatives.entries()) {
        if (!powers[i]) continue;
        const e = [...powers];
        e[i]--;
        derivative = derivative.add(
          new SparsePolynomial(ring, [[e, k]])
            .scale([BigInt(powers[i]), 1n])
            .mul(multiplier),
        );
      }
    }
    const quotient = derivative
      .sub(p!)
      .quotient(
        tangent ? s.mul(c).sub(unit) : s.pow(2).add(c.pow(2)).sub(unit),
      );
    if (!quotient) return unresolved;
    if (tangent)
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "The exact angular derivative equals the original rational trigonometric polynomial on each pole-free component. The zero-slope branch integrates a constant.",
        artifact: {
          phase: angle,
          slope: slope!,
          reciprocalIdentityQuotient: quotient.toJSON(),
        },
      };
    return {
      status: "proven",
      reason:
        "Termwise differentiation in the affine angle reproduces the integrand modulo the unit-circle identity. For zero slope the integrand is constant in x.",
      artifact: {
        phase: angle,
        slope: slope!,
        circleQuotient: quotient.toJSON(),
      },
    };
  }
  return {
    value,
    assess,
    premises,
    method: tangent
      ? "reduction of powers of tangent and cotangent"
      : "reduction of powers of sine and cosine",
  };
}
