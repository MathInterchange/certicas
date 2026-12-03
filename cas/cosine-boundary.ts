// Some complex evaluators retain the side of a negative real cosine through
// signed zero. This explicit policy is supported for a shifted secant quotient.
import type { Formula } from "./logarithmic.ts";
import { waveTransport } from "./wave-series-component.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
type F = Formula;
const node = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h && f.length === n + 1;
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
export function cosineBoundaryPhase(f: F) {
  if (
    !node(f, "Divide", 2) ||
    !node(f[1], "Power", 2) ||
    !node(f[2], "Power", 2)
  )
    return;
  const [cos, exponent] = f[2].slice(1),
    sum = f[1][1];
  if (
    !node(cos, "Cos", 1) ||
    !node(exponent, "Divide", 2) ||
    exponent[2] !== 2 ||
    typeof exponent[1] !== "number" ||
    !Number.isSafeInteger(exponent[1]) ||
    exponent[1] % 2 === 0
  )
    return;
  if (
    !node(sum, "Add", 2) ||
    typeof sum[1] !== "string" ||
    sum[1] === "x" ||
    !node(sum[2], "Multiply", 2) ||
    sum[2][1] !== sum[1] ||
    !same(sum[2][2], ["Sec", cos[1]])
  )
    return;
  // With real scalar offset c, the phase c+d*x has positive imaginary zero
  // on the evaluator's real stencil, including a negative real speed d.
  const phase = cos[1];
  if (
    !node(phase, "Add", 2) ||
    typeof phase[1] !== "string" ||
    phase[1] === "x" ||
    !node(phase[2], "Multiply", 2) ||
    typeof phase[2][1] !== "string" ||
    phase[2][2] !== "x"
  )
    return;
  return phase;
}
export function cosineBoundaryTransport(f: F, params: readonly string[]) {
  const phase = cosineBoundaryPhase(f),
    inner = phase && waveTransport(f, params);
  if (!phase || !inner || !node(f, "Divide", 2) || !node(f[1], "Power", 2))
    return;
  const base = inner.value();
  if (
    !(node(base, "TaylorTransport", 7) || node(base, "TaylorTransport", 8)) ||
    typeof base[2] !== "object" ||
    base[2][0] !== "List"
  )
    return;
  const cosine: F = ["Cos", phase],
    sine: F = ["Sin", phase];
  const sign: F = [
    "Which",
    [
      "And",
      ["Equal", ["Im", "x"], 0],
      ["Less", ["Re", cosine], 0],
      ["Greater", ["Re", sine], 0],
    ],
    -1,
    "True",
    1,
  ];
  const poles: F = ["List", ...base[2].slice(1), ["Add", 1, cosine]];
  const source = typeof base[8] === "object" ? base[8] : base[2];
  const boundaries: F = [
    "List",
    ...source.slice(1),
    ["IfPositive", f[1][2], 1, ["Add", 1, cosine]],
  ];
  const value: F = [
    "TaylorTransport",
    phase,
    poles,
    base[3],
    base[4],
    base[5],
    ["Multiply", sign, base[6]],
    "x",
    boundaries,
  ];
  const premises = [
    {
      id: "regular-wave-chart",
      expression: mathExpression([
        "ComponentWaveChart",
        phase,
        poles,
        base[3],
        boundaries,
        "x",
      ]),
    },
  ];
  return {
    method: "half-integer cosine on a specified side of the cut",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      const proof = inner.assess(base);
      if (!same(candidate, value) || proof.status !== "proven")
        return {
          status: "unchecked",
          open: ["cosine_cut_side"],
          reason: "The cut multiplier or the underlying Taylor system differs.",
        };
      return {
        status: "proven",
        used: ["regular-wave-chart"],
        reason:
          "At a real angle θ the imaginary part of cos(θ+iε) is −sin(θ)sinh(ε). On the lower lip of a negative cosine, an odd half-integer power changes sign. The offset sum retains its upper-lip value. The sign is locally constant on each declared real interval, and complex endpoints use the principal powers directly.",
        artifact: { inner: proof.artifact, terminalMultiplier: sign },
      };
    },
  };
}
