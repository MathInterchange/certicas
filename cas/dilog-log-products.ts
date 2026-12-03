import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  coefficients,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import type { Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
export function dilogLogProduct(input: F, parameters: readonly string[]) {
  const parts: F[] = [],
    ring = new SparseRing(["x", ...parameters], "lex");
  let denominator = 0;
  function split(f: F) {
    if (typeof f === "object" && f[0] === "Multiply") {
      f.slice(1).forEach(split);
    } else parts.push(f);
  }
  if (typeof input === "object" && input[0] === "Divide") {
    const d = input[2];
    if (d === "x") denominator = 1;
    else if (
      typeof d === "object" &&
      d[0] === "Power" &&
      d[1] === "x" &&
      typeof d[2] === "number" &&
      Number.isInteger(d[2]) &&
      d[2] > 0 &&
      d[2] <= 6
    )
      denominator = d[2];
    else return;
    split(input[1]);
  } else split(input);
  const dilogs = parts.filter(
    (f) => typeof f === "object" && f[0] === "PolyLog" && f[1] === 2,
  );
  if (dilogs.length !== 1) return;
  const [li] = dilogs;
  if (typeof li !== "object" || li.length !== 3) return;
  const z = li[2],
    P = expand(ring, z),
    axis = P && coefficients(P);
  if (!axis || axis.length !== 2 || axis[0] !== 0) return;
  const scale = axis[1],
    log: F = ["Ln", sub(1, z)];
  let weight = ring.constant(1),
    A: F = 0,
    B: F = 0,
    seen = false;
  const scalar = (f: F) => {
    const p = expand(ring, f);
    return p && p.terms.every(([v]) => v[0] === 0);
  };
  for (const f of parts) {
    if (f === li) continue;
    const p = expand(ring, f);
    if (p) {
      weight = weight.mul(p);
      continue;
    }
    if (seen) return;
    seen = true;
    if (same(f, log)) {
      B = 1;
      continue;
    }
    if (
      typeof f !== "object" ||
      f[0] !== "Add" ||
      f.length !== 3 ||
      !scalar(f[1])
    )
      return;
    A = f[1];
    const t = f[2];
    if (
      typeof t !== "object" ||
      t[0] !== "Multiply" ||
      t.length !== 3 ||
      !scalar(t[1]) ||
      !same(t[2], log)
    )
      return;
    B = t[1];
  }
  const w = coefficients(weight);
  if (!seen || !w || w.length > 10) return;
  const H = (word: string): F =>
    word === ""
      ? 1
      : ["HarmonicPolylog", ["List", ...Array.from(word, Number)], z];
  const power = (n: number): F => (n === 0 ? 1 : n === 1 ? z : ["Power", z, n]);
  // J_k(w) integrates z^k H_w(z). Each integration by parts removes one letter.
  function moment(k: number, word: string): F {
    if (k === -1) return word ? H("0" + word) : ["Ln", z];
    const j = k + 1,
      tail = word.slice(1);
    if (!word) return div(power(j), j);
    let correction: F;
    if (word[0] === "0") correction = moment(k, tail);
    else {
      correction = H("1" + tail);
      if (j > 0)
        for (let t = 0; t < j; t++)
          correction = sub(correction, moment(t, tail));
      else
        for (let t = j; t < 0; t++)
          correction = add(correction, moment(t, tail));
    }
    return div(sub(mul(power(j), H(word)), correction), j);
  }
  let value: F = 0;
  for (let i = 0; i < w.length; i++)
    if (w[i] !== 0) {
      const k = i - denominator;
      const mixed = add(moment(k, "101"), mul(2, moment(k, "011")));
      value = add(
        value,
        div(mul(w[i], sub(mul(A, moment(k, "01")), mul(B, mixed))), [
          "Power",
          scale,
          k + 1,
        ]),
      );
    }
  const guards: F[] = [
    ["NotEqual", scale, 0],
    ["Greater", ["Re", z], 0],
    ["Less", ["Abs", z], 1],
  ];
  const premises = guards.map((g, i) => ({
    id: "harmonic-polylog-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: "integrate a Laurent polynomial against shuffled dilogarithms",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      return same(v, value)
        ? {
            status: "proven",
            used: premises.map((p) => p.id),
            reason:
              "In z=cx, Li₂(z)=H_01(z) and log(1−z)=−H_1(z). Shuffling the two words gives H_101+2H_011. Each power of z is integrated by parts; deleting the first letter differentiates H with kernel 1/z or 1/(1−z). Polynomial division handles the latter kernel, and the 1/z resonance prefixes a zero. The disk and logarithm chart keep every word on its defining branch.",
            artifact: {
              scale,
              laurentOffset: -denominator,
              shuffle: ["101", "011", "011"],
            },
          }
        : {
            status: "unchecked",
            open: ["shuffle_and_laurent_recurrence"],
            reason:
              "The submitted words or Laurent coefficients differ from the checked recurrence.",
          };
    },
  };
}
