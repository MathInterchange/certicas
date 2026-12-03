import { circularBeta } from "./circular-beta.ts";
import { shiftedCircularBeta } from "./shifted-circular-beta.ts";
import { oneWavePole } from "./one-wave-pole.ts";
import { type Formula } from "./logarithmic.ts";
import { trigLaurent } from "./trig-laurent.ts";
import { affineTrigPole } from "./affine-trigonometric-pole.ts";
import { rationalWave } from "./half-angle.ts";
import { inverseMoments } from "./inverse-moments.ts";
import { pullCoordinate, pushCoordinate } from "./trig-substitution.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
type Coordinate = {
  g: Formula;
  scale: Formula;
  source: Formula;
  guard?: Formula;
  logCoordinate?: { order: Formula; argument: Formula };
};
function substitution(
  input: Formula,
  parameters: readonly string[],
): Coordinate | undefined {
  if (typeof input !== "object" || input.length !== 3) return;
  const [op, n, d] = input;
  if (op === "Divide" && d === "x") {
    function findLog(f: Formula): Coordinate | undefined {
      if (typeof f !== "object") return;
      if (f[0] === "Ln" && f.length === 2) {
        const arg = f[1],
          scalar = (v: Formula) =>
            typeof v === "number" ||
            (typeof v === "string" && parameters.includes(v));
        const weighted =
          typeof arg === "object" && arg[0] === "Multiply"
            ? scalar(arg[1])
              ? arg[2]
              : scalar(arg[2])
                ? arg[1]
                : undefined
            : arg;
        const order =
          weighted === "x"
            ? 1
            : weighted &&
                typeof weighted === "object" &&
                weighted[0] === "Power" &&
                weighted[1] === "x" &&
                scalar(weighted[2])
              ? weighted[2]
              : undefined;
        if (order !== undefined)
          return {
            g: f,
            scale: ["Divide", 1, order],
            source: n,
            guard: ["NotEqual", "x", 0],
            logCoordinate: { order, argument: arg },
          };
      }
      for (const child of f.slice(1)) {
        const c = findLog(child);
        if (c) return c;
      }
    }
    const candidate = findLog(n);
    if (candidate) return candidate;
  }
  if (op === "Divide" && same(d, ["Sqrt", "x"]))
    return { g: d, scale: 2, source: n, guard: ["Greater", "x", 0] };
  if (op === "Divide" && same(d, ["Power", "x", 2])) {
    // Represent c/x as c times the coordinate 1/x, preserving its pole.
    function rewrite(f: Formula): Formula {
      if (typeof f !== "object") return f;
      if (f[0] === "Divide" && f[2] === "x")
        return ["Multiply", rewrite(f[1]), ["Divide", 1, "x"]];
      return [f[0], ...f.slice(1).map(rewrite)];
    }
    return {
      g: ["Divide", 1, "x"],
      scale: -1,
      source: rewrite(n),
      guard: ["NotEqual", "x", 0],
    };
  }
  if (
    op === "Divide" &&
    typeof d === "object" &&
    d[0] === "Exp" &&
    d.length === 2
  ) {
    const arg = d[1];
    if (
      typeof arg === "object" &&
      arg[0] === "Multiply" &&
      typeof arg[1] === "number" &&
      Number.isSafeInteger(arg[1]) &&
      arg[1] !== 0 &&
      arg[2] === "x"
    ) {
      const k = -arg[1];
      return {
        g: ["Exp", ["Multiply", k, "x"]],
        scale: ["Divide", 1, k],
        source: n,
      };
    }
  }
  // h=x^k has h'=k*x^(k-1), including its zero at the origin.
  const factors =
    op === "Multiply"
      ? [
          [n, d],
          [d, n],
        ]
      : op === "Divide"
        ? [[n, ["Divide", 1, d] as Formula]]
        : [];
  for (const [w, source] of factors) {
    if (
      op === "Multiply" &&
      typeof w === "object" &&
      w[0] === "Exp" &&
      w[1] === "x"
    )
      return { g: w, scale: 1, source };

    const degree =
      w === "x"
        ? 1
        : typeof w === "object" && w[0] === "Power" && w[1] === "x"
          ? w[2]
          : undefined;
    if (
      typeof degree === "number" &&
      Number.isInteger(degree) &&
      degree >= 1 &&
      degree < 12
    ) {
      const k = degree + 1;
      return { g: ["Power", "x", k], scale: ["Divide", 1, k], source };
    }
  }
}
export function waveSubstitution(
  input: Formula,
  parameters: readonly string[],
) {
  const sub = substitution(input, parameters);
  if (!sub) return;
  const { g, scale, guard } = sub,
    expression = pullCoordinate(sub.source, g);
  if (expression === undefined) return;
  const inner =
    trigLaurent(expression, parameters) ??
    affineTrigPole(expression, parameters) ??
    rationalWave(expression, parameters) ??
    inverseMoments(expression, parameters) ??
    oneWavePole(expression, parameters) ??
    circularBeta(expression, parameters) ??
    shiftedCircularBeta(expression, parameters);
  if (!inner) return;
  const F = inner.value();
  if (F === undefined) return;
  const premises = inner.premises.map((p) => ({
    id: p.id,
    expression: mathExpression(
      pushCoordinate(JSON.parse(p.expression.source.text), g),
    ),
  }));
  if (guard)
    premises.push({
      id: "substitution-domain",
      expression: mathExpression(guard),
    });
  const moving: Formula = ["Multiply", scale, pushCoordinate(F, g)];
  const coordinate = sub.logCoordinate;
  if (coordinate)
    premises.push({
      id: "positive-log-argument",
      expression: mathExpression(["Greater", coordinate.argument, 0]),
    });
  const stationary: Formula = [
    "Multiply",
    sub.source,
    ["Divide", ["Ln", ["Power", "x", 2]], 2],
  ];
  const split =
    coordinate &&
    (typeof coordinate.order !== "number" || coordinate.order === 0);
  const value: Formula = split
    ? ["Which", ["Equal", coordinate.order, 0], stationary, "True", moving]
    : moving;

  function assess(v: Formula): Verdict {
    if (split) {
      if (
        typeof v !== "object" ||
        v[0] !== "Which" ||
        v.length !== 5 ||
        !same(v[1], ["Equal", coordinate!.order, 0]) ||
        !same(v[2], stationary) ||
        v[3] !== "True"
      )
        return {
          status: "unchecked",
          reason:
            "The zero-order logarithmic coordinate needs its own primitive.",
          open: ["stationary_logarithm"],
        };
      v = v[4];
    }
    const body =
      typeof v === "object" &&
      v[0] === "Multiply" &&
      v.length === 3 &&
      same(v[1], scale)
        ? pullCoordinate(v[2], g)
        : undefined;
    const proof = body === undefined ? undefined : inner!.assess(body);
    if (proof?.status !== "proven")
      return {
        status: "unchecked",
        reason: "The submitted composition or its chain factor is unresolved.",
        open: ["wave_substitution_derivative"],
      };
    return {
      status: "proven",
      used: [
        ...(proof.used ?? []),
        ...(guard ? ["substitution-domain"] : []),
        ...(coordinate ? ["positive-log-argument"] : []),
      ],
      reason:
        "The chain factor of the submitted substitution reproduces the original differential on its stated domain. Its inner primitive passed an exact derivative check.",
      artifact: {
        substitution: g,
        chainMultiplier: scale,
        innerInput: expression,
        innerCertificate: proof.artifact,
      },
    };
  }
  return {
    method: "elementary change of variable for a wave or inverse wave",
    value: () => value,
    premises,
    assess,
  };
}
