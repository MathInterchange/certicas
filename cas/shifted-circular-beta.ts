// The real identities 1 ± cos(2h) are squares on every quadrant. Retain the
// square inside the original power, including when its multiplier is negative.
import { circularBeta } from "./circular-beta.ts";
import { circularBetaSum } from "./circular-beta-sum.ts";
import type { Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
  renameAtoms,
} from "./polynomial-primitive.ts";
import type { Verdict } from "./trace.ts";

export function shiftedCircularBeta(
  input: Formula,
  parameters: readonly string[],
) {
  if (parameters.includes("waveSlot")) return;
  const ring = new SparseRing(["waveSlot", ...parameters], "lex");
  const atoms = new Map(parameters.map((p) => [JSON.stringify(p), p]));
  function waveIn(f: Formula): Formula | undefined {
    if (typeof f !== "object") return;
    if (f[0] === "Sin" || f[0] === "Cos" || f[0] === "Cosh") return f;
    for (const child of f.slice(1)) {
      const w = waveIn(child);
      if (w) return w;
    }
  }
  function shift(f: Formula, wave: Formula) {
    if (typeof f !== "object" || (f[0] !== "Add" && f[0] !== "Subtract"))
      return;
    const poly = expand(
      ring,
      renameAtoms(f, new Map([...atoms, [JSON.stringify(wave), "waveSlot"]])),
    );
    if (!poly || poly.terms.some(([e]) => e[0] > 1)) return;
    const offset = coefficientX(poly, 0),
      slope = coefficientX(poly, 1);
    if (!offset.terms.length) return;
    const plus = slope.equals(offset);
    if (!plus && !slope.equals(offset.scale([-1n, 1n]))) return;
    const twice = polynomialFormula(offset.scale([2n, 1n]));
    if (twice !== undefined) return { plus, twice };
  }
  function find(v: Formula): Formula | undefined {
    if (typeof v !== "object") return;
    if (v[0] === "Add" || v[0] === "Subtract") {
      const w = waveIn(v);
      if (w && shift(v, w)) return w;
    }
    for (const child of v.slice(1)) {
      const w = find(child);
      if (w) return w;
    }
  }
  const wave = find(input);
  if (typeof wave !== "object" || wave.length !== 2) return;
  const phase = wave[1],
    rotated = wave[0] === "Sin",
    hyper = wave[0] === "Cosh";
  const half: Formula = ["Divide", phase, 2];
  const h: Formula = rotated ? ["Subtract", half, ["Divide", "Pi", 4]] : half;
  const s: Formula = [hyper ? "Sinh" : "Sin", h],
    c: Formula = [hyper ? "Cosh" : "Cos", h];
  function rewrite(v: Formula): Formula {
    if (typeof v !== "object") return v;
    const match = shift(v, wave!);
    if (match)
      return [
        "Multiply",
        hyper && !match.plus ? ["Negate", match.twice] : match.twice,
        ["Power", match.plus ? c : s, 2],
      ];
    if (v.length === 2 && JSON.stringify(v[1]) === JSON.stringify(phase)) {
      const diagonal: Formula = [
        hyper ? "Add" : "Subtract",
        1,
        ["Multiply", 2, ["Power", s, 2]],
      ];
      const cross: Formula = ["Multiply", rotated ? -2 : 2, ["Multiply", s, c]];
      const sine = rotated ? diagonal : cross,
        cosine = rotated ? cross : diagonal;
      if (hyper !== v[0].endsWith("h")) return v;
      switch (hyper ? v[0].slice(0, -1) : v[0]) {
        case "Sin":
          return sine;
        case "Cos":
          return cosine;
        case "Sec":
          return ["Divide", 1, cosine];
        case "Csc":
          return ["Divide", 1, sine];
        case "Tan":
          return ["Divide", sine, cosine];
        case "Cot":
          return ["Divide", cosine, sine];
      }
    }
    return [v[0], ...v.slice(1).map(rewrite)];
  }
  const transformed = rewrite(input);
  const study =
    circularBeta(transformed, parameters) ??
    circularBetaSum(transformed, parameters);
  if (!study) return;
  return {
    method: hyper
      ? "hyperbolic half-angle squares followed by beta moments"
      : "real half-angle squares followed by circular beta moments",
    premises: study.premises,
    value: study.value,
    assess(v: Formula): Verdict {
      const proof = study.assess(v);
      return proof.status !== "proven"
        ? proof
        : {
            ...proof,
            reason:
              "The real double-angle identities replace each shifted wave with a scaled square inside its original power. " +
              proof.reason,
            artifact: {
              phase,
              halfAngle: h,
              transformed,
              moments: proof.artifact,
            },
          };
    },
  };
}
