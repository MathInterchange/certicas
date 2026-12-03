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

type Term = { coefficient: F; xOrder: F; logOrder: F };
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
const pow = (a: F, k: F): F => (k === 0 ? 1 : k === 1 ? a : ["Power", a, k]);

// Polynomial in x^m and L^q, where L=log(c x^n), with measure dx/x.
export function logBinomialSection(input: F, parameters: readonly string[]) {
  const guards = new Map<string, F>();
  const guard = (g: F) => guards.set(JSON.stringify(g), g);
  const scalar = (f: F) =>
    typeof f === "number" || (typeof f === "string" && parameters.includes(f));
  function natural(k: F) {
    if (typeof k === "number") return Number.isSafeInteger(k) && k >= 0;
    if (!scalar(k)) return false;
    guard(["Element", k, "Integers"]);
    guard(["GreaterEqual", k, 0]);
    return true;
  }
  let logarithm: F | undefined, slope: F | undefined, argument: F | undefined;
  function term(f: F): Term | undefined {
    if (scalar(f)) return { coefficient: f, xOrder: 0, logOrder: 0 };
    if (is(f, "Multiply") && f.length === 3) {
      const a = term(f[1]),
        b = term(f[2]);
      if (!a || !b) return;
      return {
        coefficient: mul(a.coefficient, b.coefficient),
        xOrder: add(a.xOrder, b.xOrder),
        logOrder: add(a.logOrder, b.logOrder),
      };
    }
    const base = is(f, "Power") ? f[1] : f,
      k = is(f, "Power") ? f[2] : 1;
    if (!scalar(k)) return;
    if (base === "x") return { coefficient: 1, xOrder: k, logOrder: 0 };
    if (!is(base, "Ln") || !natural(k)) return;
    if (logarithm === undefined) {
      const line = logPhase(base, parameters);
      if (!line) return;
      logarithm = base;
      slope = line.logarithmicSlope;
      argument = line.argument;
    } else if (JSON.stringify(base) !== JSON.stringify(logarithm)) return;
    return { coefficient: 1, xOrder: 0, logOrder: k };
  }
  const pieces: F[] = [];
  function split(f: F) {
    if (is(f, "Multiply")) f.slice(1).forEach(split);
    else pieces.push(f);
  }
  if (is(input, "Divide") && input.length === 3 && input[2] === "x")
    split(input[1]);
  else {
    split(input);
    const i = pieces.findIndex(
      (f) => is(f, "Power") && f[1] === "x" && f[2] === -1,
    );
    if (i < 0) return;
    pieces.splice(i, 1);
  }
  const i = pieces.findIndex((f) => is(f, "Power") && is(f[1], "Add"));
  if (i < 0 || pieces.length > 2) return;
  const [binomial] = pieces.splice(i, 1);
  if (
    !is(binomial, "Power") ||
    !is(binomial[1], "Add") ||
    binomial[1].length !== 3 ||
    !natural(binomial[2])
  )
    return;
  const a = term(binomial[1][1]),
    b = term(binomial[1][2]);
  if (!a || !b) return;
  const weight = pieces[0] ?? 1;
  const terms = (is(weight, "Add") ? weight.slice(1) : [weight]).map(term);
  if (!slope || !logarithm || !argument || terms.some((t) => !t)) return;
  const L = logarithm,
    n = slope,
    p = binomial[2];
  guard(["NotEqual", n, 0]);
  guard(["Greater", ["Re", "x"], 0]);
  guard(["Greater", ["Re", argument], 0]);
  let j = "binomialIndex";
  while (parameters.includes(j)) j += "A";
  const k = sub(p, j),
    c = mul(
      ["Binomial", p, j],
      mul(pow(a.coefficient, j), pow(b.coefficient, k)),
    );
  let sum: F = 0;
  for (const w of terms) {
    if (!w) return;
    const M = add(w.xOrder, add(mul(j, a.xOrder), mul(k, b.xOrder)));
    const Q = add(w.logOrder, add(mul(j, a.logOrder), mul(k, b.logOrder)));
    const q1 = add(Q, 1);
    const kummer: F = [
      "Hypergeometric1F1",
      1,
      add(q1, 1),
      mul(-1, mul(div(M, n), L)),
    ];
    sum = add(
      sum,
      div(
        mul(w.coefficient, mul(pow("x", M), mul(pow(L, q1), kummer))),
        mul(n, q1),
      ),
    );
  }
  const value: F = ["Sum", mul(c, sum), ["Limits", j, 0, p]];
  const premises = [...guards.values()].map((g, i) => ({
    id: "log-binomial-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: "integrate binomial sections in a logarithmic coordinate",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      return JSON.stringify(v) === JSON.stringify(value)
        ? {
            status: "proven",
            used: premises.map((v) => v.id),
            reason:
              "Expand the nonnegative integer binomial power. Each term in dx/x is x^M L^Q with L′=n/x. By Kummer’s entire series, the derivative of L^(Q+1) exp(kL) 1F1(1;Q+2;−kL)/(Q+1) is exp(kL)L^Q, including k=0. The ratio x^M exp(−ML/n) is locally constant on the declared branch. All Q are nonnegative integers, so zeros of L are admitted.",
            artifact: { logarithm: L, logarithmicSlope: n, binomialOrder: p },
          }
        : {
            status: "unchecked",
            open: ["binomial_kummer_coefficients"],
            reason:
              "The submitted finite sum differs from the expansion of the input.",
          };
    },
  };
}
