import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { timesF as mul } from "./laurent-poles.ts";
import { waveTransport } from "./wave-series-component.ts";
import { mathExpression } from "./mathjson.ts";

const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
export function entireWaveAmplitude(input: F, parameters: readonly string[]) {
  if (!is(input, "Multiply") || input.length !== 3) return;
  const ring = new SparseRing(["x", ...parameters], "lex");
  for (const [a, w] of [
    [input[1], input[2]],
    [input[2], input[1]],
  ]) {
    if (typeof a !== "object") continue;
    const guards: F[] = [];
    let amplitude: F;
    if (
      a.length === 2 &&
      ["Exp", "Sin", "Cos", "Cosh", "Sinh"].includes(a[0]) &&
      expand(ring, a[1])
    )
      amplitude = a;
    else if (is(a, "Power") && a.length === 3 && expand(ring, a[2])) {
      const base = expand(ring, a[1]);
      if (!base || base.terms.some(([v]) => v[0])) continue;
      guards.push(["Greater", a[1], 0]);
      amplitude = ["Exp", mul(["Ln", a[1]], a[2])];
    } else continue;
    const inner =
      waveTransport(w, parameters, "circular", true) ??
      waveTransport(w, parameters, "hyperbolic", true);
    if (!inner) continue;
    const bare = inner.value(),
      receipt = inner.assess(bare);
    if (
      receipt.status !== "proven" ||
      !is(bare, "TaylorTransport") ||
      bare.length !== 8
    )
      continue;
    const value: F = [
      bare[0],
      ...bare.slice(1, 4),
      mul(amplitude, bare[4]),
      ...bare.slice(5),
    ];
    const premises = [
      ...inner.premises,
      ...guards.map((g, i) => ({
        id: "entire-weight-" + i,
        expression: mathExpression(g),
      })),
    ];
    return {
      method:
        "integrate an entire amplitude times an affine wave by Taylor recurrence",
      complexVariable: true,
      premises,
      value: () => structuredClone(value),
      assess(f: F): Verdict {
        if (JSON.stringify(f) !== JSON.stringify(value))
          return {
            status: "unchecked",
            open: ["weighted_wave_recurrence"],
            reason:
              "The submitted forcing coefficient or homogeneous equation differs.",
          };
        return {
          status: "proven",
          used: premises.map((p) => p.id),
          reason:
            "The wave certificate supplies a triangular system G′=P V, V′=R V. Multiplying P by the stated entire function preserves its regular chart and multiplies the derivative by that amplitude. Taylor convolution and division by k+1 give the primitive with the same component anchor.",
          artifact: { amplitude, inner: receipt.artifact },
        };
      },
    };
  }
}
