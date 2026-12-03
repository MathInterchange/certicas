import type { Formula as F } from "./logarithmic.ts";
import { logPhase } from "./log-phase.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const node = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
export function logPolylogLadder(input: F, parameters: readonly string[]) {
  const scalar = (f: F): boolean =>
    typeof f === "number" ||
    (typeof f === "string" && parameters.includes(f)) ||
    (typeof f === "object" &&
      ["Add", "Subtract", "Multiply", "Divide", "Negate"].includes(f[0]) &&
      f.slice(1).every(scalar));
  let body: F = input;
  if (node(input, "Divide") && input[2] === "x") body = input[1];
  else if (
    node(input, "Multiply") &&
    JSON.stringify(input[2]) === JSON.stringify(["Power", "x", -1])
  )
    body = input[1];
  else return;
  if (!node(body, "Multiply") || body.length !== 3) return;
  function split(f: F, h: string, unit: number): [F, F] {
    if (node(f, h) && f.length === 3) {
      if (scalar(f[1])) return [f[1], f[2]];
      if (scalar(f[2])) return [f[2], f[1]];
    }
    return [unit, f];
  }
  for (const [one, two] of [
    [body[1], body[2]],
    [body[2], body[1]],
  ]) {
    const [L, p] = node(one, "Power") ? [one[1], one[2]] : [one, 1];
    const phase = logPhase(L, parameters);
    if (!phase || phase.wave || phase.reciprocal || !scalar(p)) continue;
    if (typeof p === "number" && (!Number.isSafeInteger(p) || p < 0)) continue;
    const [offset, z] = split(two, "Add", 0),
      [factor, l] = split(z, "Multiply", 1);
    if (!node(l, "Ln")) continue;
    const [c, q] = split(l[1], "Multiply", 1),
      [bin, r] = node(q, "Power") ? [q[1], q[2]] : [q, 1];
    if (!scalar(r) || !node(bin, "Add")) continue;
    const [a, term] = split(bin, "Add", 0),
      [b, X] = split(term, "Multiply", 1);
    if (a === 0) continue;
    const m =
      X === "x"
        ? 1
        : node(X, "Power") && X[1] === "x"
          ? X[2]
          : node(X, "Sqrt") && X[1] === "x"
            ? div(1, 2)
            : undefined;
    if (m === undefined || !scalar(m)) continue;
    const guards: F[] = [
      ["Greater", ["Re", "x"], 0],
      ["Greater", ["Re", phase.argument], 0],
      ["Greater", a, 0],
      ["Greater", c, 0],
      ["NotEqual", m, 0],
      ["NotEqual", phase.logarithmicSlope, 0],
      ["Greater", ["Re", bin], 0],
      ["Less", ["Abs", mul(r, ["Im", ["Ln", bin]])], "Pi"],
    ];
    if (typeof p !== "number")
      guards.push(["Element", p, "Integers"], ["GreaterEqual", p, 0]);
    let j = "polylogIndex";
    while (parameters.includes(j)) j += "A";
    const k = phase.logarithmicSlope,
      amplitude = add(offset, mul(factor, add(["Ln", c], mul(r, ["Ln", a]))));
    const elementary = div(
      mul(amplitude, ["Power", L, add(p, 1)]),
      mul(k, add(p, 1)),
    );
    const falling = div(["Factorial", p], ["Factorial", sub(p, j)]);
    const summand = mul(
      mul(falling, ["Power", div(mul(-1, k), m), j]),
      mul(
        ["Power", L, sub(p, j)],
        ["PolyLog", add(2, j), mul(-1, mul(div(b, a), X))],
      ),
    );
    const value = sub(
      elementary,
      mul(div(mul(factor, r), m), ["Sum", summand, ["Limits", j, 0, p]]),
    );
    const premises = guards.map((g, i) => ({
      id: "polylog-ladder-" + i,
      expression: mathExpression(g),
    }));
    return {
      method:
        "integrate logarithmic powers by a finite polylogarithm recurrence",
      complexVariable: true,
      premises,
      value: () => structuredClone(value),
      assess(v: F): Verdict {
        return JSON.stringify(v) === JSON.stringify(value)
          ? {
              status: "proven",
              used: premises.map((v) => v.id),
              reason:
                "Split the logarithm of the scaled binomial on its principal chart. In d(log x), the first logarithmic factor has constant slope K; the derivative of Li_s(−b x^m/a) is m Li_(s−1). Integration by parts lowers the polynomial log order at each step. The finite sum telescopes down to Li_1(z)=−log(1−z).",
              artifact: { logarithmicSlope: k, degree: p, argumentDegree: m },
            }
          : {
              status: "unchecked",
              open: ["polylog_recurrence"],
              reason:
                "The submitted order, argument or coefficient differs from the finite integration-by-parts recurrence.",
            };
      },
    };
  }
}
