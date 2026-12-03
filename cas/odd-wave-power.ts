// Take one transverse derivative from the amplitude, then use the circle
// or hyperbola identity to reduce all remaining even powers.
import { SparseRing, SparsePolynomial } from "./sparse.ts";
import {
  expand,
  renameAtoms,
  polynomialFormula,
  coefficientX,
} from "./polynomial-primitive.ts";
import { type Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
import { pushCoordinate } from "./trig-substitution.ts";
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 0 || b === 0 ? 0 : a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const pow = (v: Formula, n: number): Formula =>
  n === 0 ? 1 : n === 1 ? v : ["Power", v, n];
const neg = (v: Formula): Formula =>
  typeof v === "number" ? -v : ["Negate", v];
const whenZero = (v: Formula, a: Formula, b: Formula): Formula =>
  typeof v === "number"
    ? v === 0
      ? a
      : b
    : ["Which", ["Equal", v, 0], a, "True", b];
const waves = ["Sin", "Cos", "Sinh", "Cosh"];
function firstWave(v: Formula): Formula | undefined {
  if (typeof v !== "object") return;
  if (v.length === 2 && waves.includes(v[0])) return v;
  for (const a of v.slice(1)) {
    const w = firstWave(a);
    if (w) return w;
  }
}
function factors(v: Formula): Formula[] {
  return typeof v === "object" && v[0] === "Multiply"
    ? [...factors(v[1]), ...factors(v[2])]
    : [v];
}
export function oddWavePower(input: Formula, params: readonly string[]) {
  if (typeof input !== "object" || params.includes("waveSlot")) return;
  const quotient = input[0] === "Divide",
    fs = factors(quotient ? input[1] : input);
  const candidates = quotient ? [input[2]] : fs;
  for (const factor of candidates) {
    if (typeof factor !== "object") continue;
    const base =
        factor[0] === "Power" || factor[0] === "Sqrt" ? factor[1] : factor,
      exponent: Formula =
        factor[0] === "Power"
          ? factor[2]
          : factor[0] === "Sqrt"
            ? ["Divide", 1, 2]
            : 1;
    const w = firstWave(base);
    if (typeof w !== "object") continue;
    const head = w[0],
      phase = w[1],
      transverse: Formula = [waves[waves.indexOf(head) ^ 1], phase];
    const R = new SparseRing(["x", ...params], "lex"),
      T = new SparseRing(["x", "waveSlot", ...params], "lex");
    const pars = params.map((p) => [JSON.stringify(p), p] as const);
    // Only the base wave may enter its own affine factor.
    const atoms = new Map<string, Formula>([...pars, [JSON.stringify(w), "x"]]);
    const L = expand(R, renameAtoms(base, atoms)),
      E = expand(R, exponent),
      angle = expand(R, phase);
    if (
      !L ||
      !E ||
      !angle ||
      L.terms.some(([e]) => e[0] > 1) ||
      E.terms.some(([e]) => e[0] > 0) ||
      angle.terms.some(([e]) => e[0] > 1)
    )
      continue;
    if (!E.terms.length) continue;
    const offset = polynomialFormula(coefficientX(L, 0)),
      slope = polynomialFormula(coefficientX(L, 1)),
      speed = polynomialFormula(coefficientX(angle, 1));
    if (
      offset === undefined ||
      slope === undefined ||
      slope === 0 ||
      speed === undefined
    )
      continue;
    atoms.set(JSON.stringify(transverse), "waveSlot");
    const others = fs.slice();
    if (!quotient) others.splice(others.indexOf(factor), 1);
    const amplitude = expand(T, renameAtoms(others.reduce(mul, 1), atoms));
    if (
      !amplitude?.terms.length ||
      amplitude.terms.some(([[i, j]]) => j % 2 !== 1 || i + j > 17)
    )
      continue;
    const y = R.generator("x"),
      one = R.constant(1),
      y2 = y.pow(2);
    const square =
      head === "Sinh"
        ? one.add(y2)
        : head === "Cosh"
          ? y2.sub(one)
          : one.sub(y2);
    let P = R.constant(0);
    for (const [[i, j, ...rest], c] of amplitude.terms)
      P = P.add(
        new SparsePolynomial(R, [[[i, ...rest], c]]).mul(
          square.pow((j - 1) / 2),
        ),
      );
    const integrated = polynomialFormula(P, true);
    if (integrated === undefined || !P.terms.length) continue;
    const weight: Formula = quotient ? ["Divide", 1, factor] : factor,
      signedOrder = quotient ? E.scale([-1n, 1n]) : E;
    let moving: Formula = 0;
    for (const i of new Set(P.terms.map(([e]) => e[0]))) {
      const coeff = polynomialFormula(coefficientX(P, i));
      if (coeff === undefined) return;
      let inner: Formula = 0,
        bin = 1;
      for (let j = 0; j <= i; j++) {
        const d = polynomialFormula(signedOrder.add(R.constant(j + 1)));
        if (d === undefined) return;
        const numerator = mul(pow(base, j + 1), weight);
        const moment = whenZero(
          d,
          mul(numerator, ["Divide", ["Ln", pow(base, 2)], 2]),
          ["Divide", numerator, d],
        );
        inner = add(inner, mul(bin, mul(pow(neg(offset), i - j), moment)));
        bin = (bin * (i - j)) / (j + 1);
      }
      moving = add(moving, mul(coeff, ["Divide", inner, pow(slope, i + 1)]));
    }
    const primitive = whenZero(
      slope,
      mul(weight, pushCoordinate(integrated, w)),
      moving,
    );
    const signedSpeed = head === "Cos" ? neg(speed) : speed;
    const F = whenZero(speed, mul("x", input), [
      "Divide",
      primitive,
      signedSpeed,
    ]);
    const restrictions: Formula[] = [];
    const constantOrder = E.terms.every(([e]) => e.every((k) => k === 0));
    if (constantOrder) {
      const [n, d] = E.terms[0]?.[1] ?? [0n, 1n];
      if (d % 2n === 0n || n < 0n || quotient)
        restrictions.push([
          d % 2n === 0n
            ? quotient || n < 0n
              ? "Greater"
              : "GreaterEqual"
            : "NotEqual",
          base,
          0,
        ]);
    } else {
      restrictions.push(["Element", factor, "Reals"]);
      if (quotient) restrictions.push(["NotEqual", factor, 0]);
    }
    const premises = restrictions.map((g, i) => ({
      id: "wave-power-domain-" + (i + 1),
      expression: mathExpression(g),
    }));
    return {
      method: "substitute the base wave in an odd transverse power",
      premises,
      value: () => structuredClone(F),
      assess(v: Formula): Verdict {
        if (JSON.stringify(v) !== JSON.stringify(F))
          return {
            status: "unchecked",
            reason:
              "The submitted real power, polynomial moments or exceptional branches differ.",
            open: ["odd_wave_derivative"],
          };
        return {
          status: "proven",
          used: premises.map((p) => p.id),
          reason:
            "An odd transverse power supplies the derivative of the base wave. The remaining even powers give the exact polynomial in that coordinate. A finite binomial expansion about the affine root reduces each term to its original real power times an integer power. Its Euler derivative gives the stated divisor, or a componentwise logarithm at resonance. Both stationary slopes are evaluated separately.",
          artifact: {
            wave: w,
            transverse,
            phaseSlope: speed,
            polynomial: P.toJSON(),
            base,
            offset,
            slope,
            order: exponent,
            reciprocal: quotient,
          },
        };
      },
    };
  }
}
