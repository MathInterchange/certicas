import { type Formula } from "./logarithmic.ts";
import { affineTrigPole } from "./affine-trigonometric-pole.ts";
import { oneWavePole } from "./one-wave-pole.ts";
import { rationalWave } from "./half-angle.ts";

// OSR products may spell a quotient with a negative integer power.
// Preserve each denominator (and each original hole) without cancellation.
export function reciprocalWave(input: Formula, parameters: readonly string[]) {
  const num: Formula[] = [],
    den: Formula[] = [];
  function collect(f: Formula) {
    if (typeof f === "object" && f[0] === "Multiply" && f.length === 3) {
      collect(f[1]);
      collect(f[2]);
      return;
    }
    if (
      typeof f === "object" &&
      f[0] === "Power" &&
      f.length === 3 &&
      typeof f[2] === "number" &&
      Number.isSafeInteger(f[2]) &&
      f[2] < 0 &&
      f[2] >= -12
    ) {
      den.push(f[2] === -1 ? f[1] : ["Power", f[1], -f[2]]);
    } else num.push(f);
  }
  collect(input);
  if (!den.length) return;
  const product = (parts: Formula[]) =>
    parts.reduce<Formula>((a, b) => (a === 1 ? b : ["Multiply", a, b]), 1);
  const quotient: Formula = ["Divide", product(num), product(den)];
  return (
    affineTrigPole(quotient, parameters) ??
    oneWavePole(quotient, parameters) ??
    rationalWave(quotient, parameters)
  );
}
