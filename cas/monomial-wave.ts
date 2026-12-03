// Exponential generating functions of the even and odd derivatives of a wave.
import { type Formula } from "./logarithmic.ts";
import { monomialDilation } from "./monomial-dilation.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function node<H extends string>(
  f: Formula,
  op: H,
  n: number,
): f is readonly [H, ...Formula[]] {
  return typeof f === "object" && f[0] === op && f.length === n + 1;
}
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const power = (a: Formula, b: Formula): Formula => ["Power", a, b];
const branch = (u: Formula, yes: Formula, no: Formula): Formula => [
  "Which",
  ["Equal", u, 0],
  yes,
  "True",
  no,
];
const logAbsX = div(["Ln", power("x", 2)], 2);
const waves = ["Sin", "Cos", "Sinh", "Cosh"];
export function monomialWave(input: Formula, parameters: readonly string[]) {
  const reserved = ["x", "PositiveInfinity", "True"];
  if (parameters.some((p) => reserved.includes(p))) return;
  function constant(f: Formula): boolean {
    if (typeof f === "number") return Number.isSafeInteger(f);
    if (typeof f === "string") return parameters.includes(f);
    if (node(f, "Negate", 1)) return constant(f[1]);
    return (
      f.length === 3 &&
      ["Add", "Subtract", "Multiply", "Divide", "Power"].includes(f[0]) &&
      constant(f[1]) &&
      constant(f[2])
    );
  }
  function monomial(f: Formula): Formula | undefined {
    if (f === "x") return 1;
    if (node(f, "Sqrt", 1) && f[1] === "x") return div(1, 2);
    if (node(f, "Power", 2) && constant(f[2])) {
      const base = f[1];
      if (
        base === "x" ||
        (node(base, "Multiply", 2) &&
          ((base[1] === "x" && constant(base[2])) ||
            (base[2] === "x" && constant(base[1]))))
      )
        return f[2];
    }
    if (node(f, "Multiply", 2)) {
      if (constant(f[1])) return monomial(f[2]);
      if (constant(f[2])) return monomial(f[1]);
    }
  }
  const isWave = (f: Formula) =>
    typeof f === "object" && waves.includes(f[0]) && f.length === 2;
  const isSquare = (f: Formula) =>
    node(f, "Power", 2) && f[2] === 2 && isWave(f[1]);
  let w: Formula = 1,
    wave = input;
  if (node(input, "Multiply", 2)) {
    if (isWave(input[1]) || isSquare(input[1])) {
      wave = input[1];
      w = input[2];
    } else {
      wave = input[2];
      w = input[1];
    }
  }
  const squared = isSquare(wave);
  if (squared && typeof wave === "object") wave = wave[1];
  if (typeof wave !== "object" || !isWave(wave)) return;
  const m = w === 1 ? 0 : monomial(w);
  if (m === undefined) return;
  const original = wave[0];
  const h = squared ? (original.endsWith("h") ? "Cosh" : "Cos") : original,
    phase = wave[1];
  let a: Formula = 0,
    z = phase;
  if (node(phase, "Add", 2)) {
    if (constant(phase[1])) {
      a = phase[1];
      z = phase[2];
    } else if (constant(phase[2])) {
      a = phase[2];
      z = phase[1];
    } else return;
  }
  const n = monomial(z);
  // Affine phases with integer polynomial amplitudes have elementary reductions.
  if (
    n === undefined ||
    (n === 1 && (w === 1 || (typeof m === "number" && m >= 0)))
  )
    return;
  if (squared) {
    a = mul(2, a);
    z = mul(2, z);
  }
  const constantPart = div(original === "Sinh" ? -1 : 1, 2),
    wavePart = div(original === "Sin" ? -1 : 1, 2);
  const amplitudeMoment = branch(add(1, m), logAbsX, div(1, add(1, m)));
  const hyper = h === "Sinh" || h === "Cosh",
    sign = hyper ? 1 : -1;
  const first: Formula = [h, a],
    other: Formula = [
      { Sin: "Cos", Cos: "Sin", Sinh: "Cosh", Cosh: "Sinh" }[h]!,
      a,
    ];
  const second: Formula = h === "Cos" ? ["Negate", other] : other;
  let j = "j";
  while (parameters.includes(j)) j += "j";
  const degree = (k: Formula) => add(add(1, m), mul(n, k));
  function sum(parity: number): Formula {
    const k = add(mul(2, j), parity),
      d = degree(k);
    const raw = div(mul(power(sign, j), branch(k, 1, power(z, k))), [
      "Factorial",
      k,
    ]);
    return [
      "Sum",
      mul(raw, branch(d, logAbsX, div(1, d))),
      ["Limits", j, 0, "PositiveInfinity"],
    ];
  }
  function value(): Formula {
    const oscillating = add(mul(first, sum(0)), mul(second, sum(1)));
    const terms = squared
      ? add(mul(constantPart, amplitudeMoment), mul(wavePart, oscillating))
      : oscillating;
    return branch("x", 0, mul(mul("x", w), terms));
  }
  function validSum(term: Formula, index: number) {
    if (!node(term, "Sum", 2) || !node(term[2], "Limits", 3)) return false;
    const [, v, lo, hi] = term[2];
    if (
      typeof v !== "string" ||
      !/^[a-zA-Z][a-zA-Z0-9_]*$/.test(v) ||
      reserved.includes(v) ||
      parameters.includes(v) ||
      lo !== 0 ||
      hi !== "PositiveInfinity"
    )
      return false;
    const k = add(mul(2, v), index),
      d = degree(k),
      body = term[1];
    if (!node(body, "Multiply", 2)) return false;
    const coefficient = body[1];
    if (
      !node(coefficient, "Divide", 2) ||
      !same(coefficient[2], ["Factorial", k]) ||
      !node(coefficient[1], "Multiply", 2)
    )
      return false;
    return (
      same(coefficient[1][1], power(sign, v)) &&
      same(coefficient[1][2], branch(k, 1, power(z, k))) &&
      same(body[2], branch(d, logAbsX, div(1, d)))
    );
  }
  function assess(candidate: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted Taylor moments leave an origin, resonance or coefficient obligation open.",
      open: ["wave_series_derivative"],
    };
    if (
      !node(candidate, "Which", 4) ||
      !same(candidate[1], ["Equal", "x", 0]) ||
      candidate[2] !== 0 ||
      candidate[3] !== "True"
    )
      return open;
    const moving = candidate[4];
    if (
      !node(moving, "Multiply", 2) ||
      !same(moving[1], mul("x", w)) ||
      !node(moving[2], "Add", 2)
    )
      return open;
    let oscillating = moving[2];
    if (squared) {
      if (
        !same(oscillating[1], mul(constantPart, amplitudeMoment)) ||
        !node(oscillating[2], "Multiply", 2) ||
        !same(oscillating[2][1], wavePart) ||
        !node(oscillating[2][2], "Add", 2)
      )
        return open;
      oscillating = oscillating[2][2];
    }
    const pair = oscillating.slice(1);
    for (const [i, t] of pair.entries()) {
      if (
        !node(t, "Multiply", 2) ||
        !same(t[1], i === 0 ? first : second) ||
        !validSum(t[2], i)
      )
        return open;
    }
    return {
      status: "proven",
      reason:
        "The two series have the initial value and first derivative of the submitted wave and the recurrence L″=±L. On each real half-line the Euler derivative of x·W·z^k has multiplier 1+m+nk. At resonance ln|x| supplies the missing derivative. Both Taylor series and their differentiated series converge locally uniformly by factorial decay. At every admitted origin the difference quotient has limit W(0)L(a+z(0)).",
      artifact: {
        amplitude: monomialDilation(w, m!, parameters),
        phaseIncrement: monomialDilation(z, n!, parameters),
        ...(squared
          ? { doubleAngle: { original, constantPart, wavePart } }
          : {}),
        initialData: [first, second],
        secondDerivativeMultiplier: sign,
        termDegree: degree("k"),
        resonancePrimitive: logAbsX,
        convergence:
          "For fixed exponents the nonzero reciprocal degrees are bounded, since the degrees are constant or form an arithmetic progression. The wave series is entire.",
        origin:
          "Positive degrees tend to zero; degree-zero monomials are constant. If a scale vanishes identically, its admitted power is constant on the source domain.",
      },
    };
  }
  return {
    method: "integrate the even and odd Taylor moments of a monomial phase",
    value,
    assess,
  };
}
