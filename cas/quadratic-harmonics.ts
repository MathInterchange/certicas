import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import type { Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const op = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
type Harmonic = { coefficient: F; constant: F; linear: F; quadratic: F };
const unit: Harmonic = { coefficient: 1, constant: 0, linear: 0, quadratic: 0 };
const combine = (a: Harmonic, b: Harmonic): Harmonic => ({
  coefficient: mul(a.coefficient, b.coefficient),
  constant: add(a.constant, b.constant),
  linear: add(a.linear, b.linear),
  quadratic: add(a.quadratic, b.quadratic),
});
const branch = (s: F, flat: F, regular: F): F =>
  s === 0
    ? flat
    : typeof s === "number"
      ? regular
      : ["Which", ["Equal", s, 0], flat, "True", regular];
function moment(a: F, b: F, t: F): F {
  const linear = branch(b, t, div(["Exp", mul(b, t)], b));
  if (a === 0) return linear;
  const offset = div(b, mul(2, a)),
    v = add(t, offset);
  return branch(
    a,
    linear,
    mul(
      ["Exp", div(mul(-1, mul(b, b)), mul(4, a))],
      mul(v, [
        "Hypergeometric1F1",
        ["Divide", 1, 2],
        ["Divide", 3, 2],
        mul(a, mul(v, v)),
      ]),
    ),
  );
}
export function quadraticHarmonics(input: F, parameters: readonly string[]) {
  const R = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => {
      const p = expand(R, f);
      return p && p.terms.every(([v]) => v[0] === 0);
    };
  const guards: F[] = [];
  let log: F | undefined,
    slope: F = 1,
    axis: F = "x",
    factor: F = 1,
    logRate: F = 0;
  let hasWave = false;
  function inspect(f: F) {
    if (typeof f !== "object") return;
    if (f[0] === "Ln") log = f;
    if (["Sin", "Cos", "Sinh", "Cosh"].includes(f[0])) hasWave = true;
    f.slice(1).forEach(inspect);
  }
  inspect(input);
  if (!hasWave) return;
  let body = input;
  function rewrite(f: F): F | undefined {
    if (JSON.stringify(f) === JSON.stringify(log)) return "x";
    if (typeof f !== "object") return f === "x" ? undefined : f;
    const args: F[] = [];
    for (const child of f.slice(1)) {
      const term = rewrite(child);
      if (term === undefined) return;
      args.push(term);
    }
    return [f[0], ...args];
  }
  if (log) {
    if (!op(log, "Ln") || log.length !== 2) return;
    const arg = log[1];
    let power: F = arg;
    if (op(arg, "Multiply") && arg.length === 3 && scalar(arg[1]))
      power = arg[2];
    if (power !== "x") {
      if (
        !op(power, "Power") ||
        power.length !== 3 ||
        power[1] !== "x" ||
        !scalar(power[2])
      )
        return;
      slope = power[2];
    }
    let m: F = 0,
      weight: F = 1;
    if (op(input, "Multiply") && input.length === 3) {
      const idx = input
        .slice(1)
        .findIndex(
          (t) =>
            op(t, "Power") &&
            t.length === 3 &&
            op(t[1], "Multiply") &&
            t[1].length === 3 &&
            t[1][2] === "x" &&
            scalar(t[1][1]) &&
            scalar(t[2]),
        );
      if (idx >= 0) {
        const w = input[idx + 1] as readonly [string, F, F];
        weight = w;
        m = w[2];
        body = input[2 - idx];
        guards.push(["Greater", (w[1] as readonly [string, F, F])[1], 0]);
      }
    }
    guards.push(
      ["NotEqual", slope, 0],
      ["Greater", ["Re", "x"], 0],
      ["Greater", ["Re", arg], 0],
    );
    // x W exp(−(1+m)L/n) is locally constant even if L has an additive branch offset.
    logRate = div(add(1, m), slope);
    axis = log;
    factor = div(
      mul(mul("x", weight), ["Exp", mul(-1, mul(logRate, axis))]),
      slope,
    );
  }
  function phase(q: F): [F, F, F] | undefined {
    const coordinate = log ? rewrite(q) : q;
    if (coordinate === undefined) return;
    const p = expand(R, coordinate);
    if (!p || p.terms.some(([e]) => e[0] > 2)) return;
    const out = [0, 1, 2].map((n) => polynomialFormula(coefficientX(p, n)));
    if (out.some((v) => v === undefined)) return;
    return out as [F, F, F];
  }
  const wave = (c: F, s: F, p: [F, F, F]): Harmonic => ({
    coefficient: c,
    constant: mul(s, p[0]),
    linear: mul(s, p[1]),
    quadratic: mul(s, p[2]),
  });
  function terms(f: F): Harmonic[] | undefined {
    if (scalar(f)) return [{ ...unit, coefficient: f }];
    if (typeof f !== "object") return;
    const [head, u, v] = f;
    if (["Add", "Subtract", "Multiply"].includes(head) && f.length === 3) {
      const a = terms(u),
        b = terms(v);
      if (!a || !b) return;
      if (head === "Add") return [...a, ...b];
      if (head === "Subtract")
        return [
          ...a,
          ...b.map((t) => ({ ...t, coefficient: mul(-1, t.coefficient) })),
        ];
      if (a.length * b.length > 48) return;
      return a.flatMap((x) => b.map((y) => combine(x, y)));
    }
    if (head === "Power" && f.length !== 3) return;
    if (head === "Power" && scalar(u)) {
      const p = phase(v);
      if (!p) return;
      if (typeof u === "number" && u <= 0) return;
      guards.push(["Greater", u, 0]);
      return [wave(1, ["Ln", u], p)];
    }
    if (
      head === "Power" &&
      typeof v === "number" &&
      Number.isInteger(v) &&
      v >= 1 &&
      v <= 5
    ) {
      const base = terms(u);
      if (!base || base.length ** v > 48) return;
      let acc = [unit];
      for (let i = 0; i < v; i++)
        acc = acc.flatMap((x) => base.map((y) => combine(x, y)));
      return acc;
    }
    if (f.length !== 2) return;
    const p = phase(u);
    if (!p) return;
    if (head === "Exp") return [wave(1, 1, p)];
    if (!["Sin", "Cos", "Sinh", "Cosh"].includes(head)) return;
    const freq = head === "Sin" || head === "Cos" ? "ImaginaryUnit" : 1;
    const odd = head === "Sin" || head === "Sinh",
      scale = div(1, odd ? mul(2, freq) : 2);
    return [
      wave(scale, freq, p),
      wave(odd ? mul(-1, scale) : scale, mul(-1, freq), p),
    ];
  }
  const modes = terms(body);
  if (!modes || modes.length > 48) return;
  let sum: F = 0;
  for (const t of modes)
    sum = add(
      sum,
      mul(
        t.coefficient,
        mul(
          ["Exp", t.constant],
          moment(t.quadratic, add(t.linear, logRate), axis),
        ),
      ),
    );
  const value = mul(factor, sum);
  const premises = [
    ...new Map(guards.map((g) => [JSON.stringify(g), g])).values(),
  ].map((g, i) => ({
    id: "harmonic-domain-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: "integrate finite exponential harmonics with quadratic phases",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      return JSON.stringify(v) === JSON.stringify(value)
        ? {
            status: "proven",
            used: premises.map((p) => p.id),
            reason:
              "The two exponential representations of each sine or cosine expand the input into finite quadratic harmonics. Completing the square gives the Kummer primitive since the derivative of z·1F1(1/2;3/2;A z²) is exp(A z²), by the entire series. Zero curvature and zero slope are separate branches. In a log coordinate L the primitive includes the exact Jacobian x/n, with the original monomial weight absorbed into the linear exponential.",
            artifact: { coordinate: axis, harmonics: modes },
          }
        : {
            status: "unchecked",
            open: ["harmonic_coefficients_and_gaussian_moment"],
            reason:
              "The submitted combination differs from the checked expansion.",
          };
    },
  };
}
