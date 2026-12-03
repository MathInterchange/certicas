// Half-integer powers of a scaled even wave power. The coefficient is
// constant on each retained component; odd absolute powers need its sign.
import type { Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { mathExpression } from "./mathjson.ts";
import { trigLaurent } from "./trig-laurent.ts";
import type { Verdict } from "./trace.ts";
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const heads = [
  "Sin",
  "Cos",
  "Tan",
  "Cot",
  "Sec",
  "Csc",
  "Sinh",
  "Cosh",
  "Tanh",
  "Coth",
  "Sech",
  "Csch",
];
function evenWave(f: Formula) {
  return typeof f === "object" &&
    f[0] === "Power" &&
    f.length === 3 &&
    typeof f[1] === "object" &&
    f[1].length === 2 &&
    heads.includes(f[1][0]) &&
    typeof f[2] === "number" &&
    Number.isSafeInteger(f[2]) &&
    f[2] > 0 &&
    f[2] <= 24 &&
    f[2] % 2 === 0
    ? { wave: f[1], degree: f[2] }
    : undefined;
}
export function absoluteWave(input: Formula, parameters: readonly string[]) {
  if (typeof input !== "object") return;
  const reciprocal =
    input[0] === "Divide" && input.length === 3 && input[1] === 1;
  const f = reciprocal ? input[2] : input;
  if (typeof f !== "object") return;
  const sqrt = f[0] === "Sqrt" && f.length === 2;
  if (!sqrt && !(f[0] === "Power" && f.length === 3)) return;
  const exponent: Formula = sqrt ? ["Divide", 1, 2] : f[2];
  if (
    typeof exponent !== "object" ||
    exponent[0] !== "Divide" ||
    exponent.length !== 3 ||
    exponent[2] !== 2 ||
    typeof exponent[1] !== "number" ||
    !Number.isSafeInteger(exponent[1]) ||
    exponent[1] % 2 === 0
  )
    return;
  const base = f[1];
  let scale: Formula = 1,
    term = evenWave(base);
  if (
    !term &&
    typeof base === "object" &&
    base.length === 3 &&
    base[0] === "Multiply"
  ) {
    term = evenWave(base[2]);
    scale = base[1];
    if (!term) {
      term = evenWave(base[1]);
      scale = base[2];
    }
  }
  if (!term) return;
  const coeff = expand(new SparseRing(["x", ...parameters], "lex"), scale);
  if (!coeff || coeff.terms.some(([e]) => e[0] !== 0)) return;
  const numerator = reciprocal ? -exponent[1] : exponent[1];
  const n = (term.degree / 2) * numerator;
  if (Math.abs(n) > 24) return;
  const { wave, degree } = term;
  const unit = ["Sec", "Csc", "Cosh", "Csch", "Coth", "Sech"].includes(wave[0]);
  const nonzero = unit || reciprocal || numerator < 0;
  if (n % 2 !== 0 && !nonzero) return;
  const monomial: Formula = n === 1 ? wave : ["Power", wave, n];
  const inner = trigLaurent(monomial, parameters);
  if (!inner) return;
  const primitive = inner.value();
  if (primitive === undefined) return;
  let multiplier: Formula, realMultiplier: Formula | undefined;
  if (nonzero) multiplier = ["Divide", input, monomial];
  else {
    // At a wave zero the ratio would have a removable hole. For even n
    // the same constant works across that zero, irrespective of sign.
    const positive: Formula =
      scale === 1 ? 1 : ["Power", scale, ["Divide", numerator, 2]];
    const extendScale = (v: Formula): Formula =>
      typeof scale === "number"
        ? scale < 0
          ? 0
          : v
        : ["Which", ["Greater", scale, 0], v, "True", 0];
    realMultiplier = extendScale(positive);
    // Keep the submitted root on nonzero arguments. Complex principal
    // continuation can choose another sign even when both germs agree on R.
    multiplier = extendScale([
      "Which",
      ["Equal", wave, 0],
      positive,
      "True",
      ["Divide", input, monomial],
    ]);
  }
  const scaled = (v: Formula): Formula =>
    v === 1 ? primitive : ["Multiply", v, primitive];
  const value = scaled(multiplier);
  const premises = [...inner.premises];
  if (reciprocal && exponent[1] < 0 && !unit)
    premises.push({
      id: "original-wave-nonzero",
      expression: mathExpression(["NotEqual", wave, 0]),
    });
  if (scale !== 1) {
    // A negative scale admits only wave zeros for a positive power. A
    // reciprocal or negative power requires a strictly positive scale.
    const domain: Formula =
      reciprocal || numerator < 0
        ? ["Greater", scale, 0]
        : unit
          ? ["GreaterEqual", scale, 0]
          : ["GreaterEqual", base, 0];
    premises.push({
      id: "real-wave-radical",
      expression: mathExpression(domain),
    });
  }
  function assess(v: Formula): Verdict {
    const checked = inner!.assess(primitive!);
    const matches =
      same(v, value) ||
      (realMultiplier !== undefined && same(v, scaled(realMultiplier)));
    if (!matches || checked.status !== "proven")
      return {
        status: "unchecked",
        open: ["absolute_wave_derivative"],
        reason:
          "The real power multiplier or the Laurent primitive is unresolved.",
      };
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      reason:
        "The real square root of an even power uses its absolute value. On each nonzero component the wave has constant sign, so the retained ratio is constant. An even nonnegative resulting exponent extends with the same coefficient across zeros. A negative scale can admit only zeros for a positive power, where the zero primitive has the requested derivative.",
      artifact: {
        wave,
        scale,
        innerPower: degree,
        twiceOuterPower: numerator,
        laurentExponent: n,
        nonzero,
        innerCertificate: checked.artifact,
      },
    };
  }
  return {
    method: "real half-integer power of an even wave power",
    premises,
    value: () => value,
    assess,
  };
}
