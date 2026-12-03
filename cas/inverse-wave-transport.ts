// Change to the principal inverse angle and check the pullback of its primitive.
import type { Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { waveTransport } from "./wave-series-component.ts";
import type { Verdict } from "./trace.ts";
type F = Formula;
const pairs: Record<string, [string, F]> = {
  Arcsin: ["Sin", ["Cos", "x"]],
  Arccos: ["Cos", ["Negate", ["Sin", "x"]]],
  Arctan: ["Tan", ["Power", ["Sec", "x"], 2]],
  Arcsinh: ["Sinh", ["Cosh", "x"]],
  Arccosh: ["Cosh", ["Sinh", "x"]],
  Arctanh: ["Tanh", ["Power", ["Sech", "x"], 2]],
};
const reciprocal: Record<string, string> = {
  Arcsec: "Arccos",
  Arccsc: "Arcsin",
  Arccot: "Arctan",
  Arcsech: "Arccosh",
  Arccsch: "Arcsinh",
  Arccoth: "Arctanh",
};
const reciprocalPairs: Record<string, [string, F]> = {
  Arcsec: ["Sec", ["Multiply", ["Sec", "x"], ["Tan", "x"]]],
  Arccsc: ["Csc", ["Negate", ["Multiply", ["Csc", "x"], ["Cot", "x"]]]],
  Arccot: ["Cot", ["Negate", ["Power", ["Csc", "x"], 2]]],
  Arcsech: ["Sech", ["Negate", ["Multiply", ["Sech", "x"], ["Tanh", "x"]]]],
  Arccsch: ["Csch", ["Negate", ["Multiply", ["Csch", "x"], ["Coth", "x"]]]],
  Arccoth: ["Coth", ["Negate", ["Power", ["Csch", "x"], 2]]],
};
function inverse(f: F, table = pairs): readonly [string, ...F[]] | undefined {
  if (typeof f !== "object") return;
  if (Object.hasOwn(table, f[0]) && f.length === 2) return f;
  for (const a of f.slice(1)) {
    const found = inverse(a, table);
    if (found) return found;
  }
}
function singlePullback(
  input: F,
  parameters: readonly string[],
  reciprocalChart = false,
) {
  const table = reciprocalChart ? reciprocalPairs : pairs;
  const inv = inverse(input, table);
  if (!inv) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    affine = expand(ring, inv[1]);
  if (!affine || affine.terms.some(([e]) => e[0] > 1)) return;
  const a = polynomialFormula(coefficientX(affine, 0)),
    b = polynomialFormula(coefficientX(affine, 1));
  if (a === undefined || b === undefined || b === 0) return;
  const [head, jacobian] = table[inv[0]],
    y: F = [head, "x"];
  const scale = (f: F): F => (b === 1 ? f : ["Divide", f, b]);
  const coordinate = scale(a === 0 ? y : ["Subtract", y, a]);
  const key = JSON.stringify(inv);
  function substitute(f: F): F {
    if (f === "x") return coordinate;
    if (typeof f !== "object") return f;
    if (JSON.stringify(f) === key) return "x";
    return [f[0], ...f.slice(1).map(substitute)];
  }
  const transformed: F = ["Multiply", substitute(input), scale(jacobian)];
  const inner = waveTransport(
    transformed,
    parameters,
    head.endsWith("h") ? "hyperbolic" : "circular",
    true,
  );
  if (!inner) return;
  const compose = (f: F): F => ["Apply", ["Function", f, "x"], inv];
  const body = inner.value(),
    value = compose(body);
  const arg: F = reciprocalChart ? ["Divide", 1, inv[1]] : inv[1];
  const principal = reciprocalChart ? reciprocal[inv[0]] : inv[0];
  const offVertical: F = [
    "Or",
    ["NotEqual", ["Re", arg], 0],
    ["Less", ["Abs", ["Im", arg]], 1],
  ];
  const offHorizontal: F = [
    "Or",
    ["NotEqual", ["Im", arg], 0],
    principal === "Arccosh"
      ? ["Greater", ["Re", arg], 1]
      : ["Less", ["Abs", ["Re", arg]], 1],
  ];
  const domain: F = [
    "And",
    ["NotEqual", b, 0],
    ...(reciprocalChart ? [["NotEqual", inv[1], 0] as F] : []),
    ["Arctan", "Arcsinh"].includes(principal) ? offVertical : offHorizontal,
  ];
  const innerDomain = JSON.parse(inner.premises[0].expression.source.text);
  const premises = [
    { id: "principal-inverse-chart", expression: mathExpression(domain) },
    {
      id: "inverse-image-of-wave-chart",
      expression: mathExpression(compose(innerDomain)),
    },
  ];
  return {
    method: "substitute the principal inverse angle",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      const proof = inner.assess(body);
      if (
        JSON.stringify(candidate) !== JSON.stringify(value) ||
        proof.status !== "proven"
      )
        return {
          status: "unchecked",
          open: ["inverse_wave_pullback"],
          reason:
            "The inverse substitution, its differential or the inner primitive differs.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "On the principal inverse chart the forward wave returns the original affine argument. Its derivative divided by the nonzero slope is the exact differential for the substitution. The inner receipt differentiates the transformed integrand on the stated chart; composition cancels the Jacobian.",
        artifact: {
          transformed,
          differential: scale(jacobian),
          inverseCoordinate: inv,
          innerCertificate: proof.artifact,
        },
      };
    },
  };
}

/** On the principal sheet acosh(u) is either i acos(u) or -i acos(u).
 * Every positive even power therefore has the same circular pullback on
 * both lips of the cut. Unpaired occurrences must retain their own branch.
 */
function evenCoshPowers(f: F, key: string, arg: F): F | undefined {
  if (typeof f !== "object") return f;
  if (f[0] === "Arccosh") return;
  if (f[0] === "Power" && JSON.stringify(f[1]) === key) {
    const n = f[2];
    if (typeof n !== "number" || !Number.isSafeInteger(n) || n <= 0 || n % 2)
      return;
    const power: F = ["Power", ["Arccos", arg], n];
    return n % 4 === 0 ? power : ["Negate", power];
  }
  const args: F[] = [];
  for (const t of f.slice(1)) {
    const a = evenCoshPowers(t, key, arg);
    if (a === undefined) return;
    args.push(a);
  }
  return [f[0], ...args];
}

export function inverseWaveTransport(input: F, parameters: readonly string[]) {
  const ordinary = singlePullback(input, parameters);
  if (!ordinary) return;
  const inv = inverse(input);
  if (inv?.[0] !== "Arccosh") return ordinary;
  const arg = inv[1],
    rewritten = evenCoshPowers(input, JSON.stringify(inv), arg);
  if (rewritten === undefined) return ordinary;
  const circular = singlePullback(rewritten, parameters);
  if (!circular) return ordinary;
  const projection: F = ["Abs", ["Re", arg]];
  const inside: F = ["Less", projection, 1],
    outside: F = ["Greater", projection, 1];
  const chart = (p: NonNullable<typeof ordinary>) =>
    p.premises.map((v) => JSON.parse(v.expression.source.text) as F);
  const domain: F = [
    "Or",
    ["And", inside, ...chart(circular)],
    ["And", outside, ...chart(ordinary)],
  ];
  const realAngle = circular.value(),
    hyperbolicAngle = ordinary.value();
  const value: F = ["Which", inside, realAngle, "True", hyperbolicAngle];
  return {
    method:
      "substitute circular and hyperbolic angles for even inverse hyperbolic cosine powers",
    complexVariable: true,
    premises: [
      { id: "even-inverse-cosh-charts", expression: mathExpression(domain) },
    ],
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      const first = circular.assess(realAngle),
        second = ordinary.assess(hyperbolicAngle);
      if (
        JSON.stringify(value) !== JSON.stringify(candidate) ||
        first.status !== "proven" ||
        second.status !== "proven"
      ) {
        return {
          status: "unchecked",
          open: ["even_inverse_cosh_pullbacks"],
          reason:
            "Both angle primitives and their exact dispatch condition must replay.",
        };
      }
      return {
        status: "proven",
        used: ["even-inverse-cosh-charts"],
        reason:
          "On the central strip the principal angles satisfy acosh(u) = ±i acos(u), by cos(i z) = cosh(z) and the principal inverse ranges. The sign cancels from each even power. Each open branch carries its own checked substitution and derivative; the vertical interfaces are excluded.",
        artifact: {
          circularInput: rewritten,
          circularPullback: first.artifact,
          hyperbolicPullback: second.artifact,
        },
      };
    },
  };
}

export function reciprocalInverseWave(input: F, parameters: readonly string[]) {
  return singlePullback(input, parameters, true);
}
