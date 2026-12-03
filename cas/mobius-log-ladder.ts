// Polynomial moments of an inverse hyperbolic function of a Möbius
// transform of a single exponential. Keep the principal-sheet constant.
import { type Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import { slopeOf } from "./affine-power.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import type { Verdict } from "./trace.ts";
const is = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const pow = (v: F, n: F): F => (n === 0 ? 1 : n === 1 ? v : ["Power", v, n]);
const fixed = (f: F, params: readonly string[]): boolean =>
  typeof f === "number"
    ? Number.isSafeInteger(f)
    : typeof f === "string"
      ? params.includes(f) || f === "ImaginaryUnit"
      : ["Add", "Subtract", "Multiply", "Negate"].includes(f[0]) &&
        f.length === (f[0] === "Negate" ? 2 : 3) &&
        f.slice(1).every((q) => fixed(q, params));
export function mobiusLogLadder(input: F, params: readonly string[]) {
  const [weight, A] = is(input, "Multiply", 2)
    ? [input[1], input[2]]
    : [1, input];
  if (!is(A, "Arctanh", 1) && !is(A, "Arccoth", 1)) return;
  const h = A[1];
  if (!is(h, "Add", 2) && !is(h, "Subtract", 2)) return;
  if (
    !fixed(h[1], params) ||
    !is(h[2], "Multiply", 2) ||
    !fixed(h[2][1], params)
  )
    return;
  const c = h[1],
    d = h[0] === "Add" ? h[2][1] : mul(-1, h[2][1]),
    wave = h[2][2];
  let p: F,
    q: F,
    r: F = 1,
    s: F,
    z: F,
    rate: F;
  const guards: F[] = [];
  if (
    is(wave, "Power", 2) &&
    typeof wave[1] === "string" &&
    params.includes(wave[1])
  ) {
    const speed = slopeOf(wave[2], params);
    if (speed === undefined || speed === 0) return;
    z = wave;
    rate = mul(speed, ["Ln", wave[1]]);
    p = c;
    q = d;
    s = 0;
    guards.push(["Greater", wave[1], 0]);
  } else if (is(wave, "Tanh", 1) || is(wave, "Coth", 1) || is(wave, "Tan", 1)) {
    const speed = slopeOf(wave[1], params);
    if (speed === undefined || speed === 0) return;
    const circular = wave[0] === "Tan",
      neg = wave[0] === "Coth" ? -1 : 1;
    const K = circular ? mul(-2, "ImaginaryUnit") : -2;
    z = ["Exp", mul(K, wave[1])];
    rate = mul(K, speed);
    // tan(theta)=-i(1-z)/(1+z); coth(theta)=(1+z)/(1-z).
    const v = circular ? mul(-1, mul("ImaginaryUnit", d)) : d;
    p = add(c, v);
    q = mul(neg, sub(c, v));
    s = neg;
  } else return;
  let m: F = 0,
    W: F = "x",
    g: F = 1;
  if (weight !== 1) {
    if (!is(weight, "Power", 2)) return;
    W = weight[1];
    m = weight[2];
    const slope = slopeOf(W, params);
    if (!slope) return;
    g = slope;
    if (typeof m === "string" && params.includes(m))
      guards.push(["Element", m, "Integers"], ["GreaterEqual", m, 0]);
    else if (
      typeof m !== "number" ||
      !Number.isSafeInteger(m) ||
      m < 0 ||
      m > 64
    )
      return;
    if (typeof g !== "number") guards.push(["NotEqual", g, 0]);
  }
  guards.push(
    ["NotEqual", rate, 0],
    ["NotEqual", add(r, p), 0],
    ["NotEqual", sub(r, p), 0],
  );
  const U = div(mul(-1, mul(add(s, q), z)), add(r, p)),
    V = div(mul(-1, mul(sub(s, q), z)), sub(r, p));
  guards.push(
    ["HolomorphicExpression", A, "x"],
    ...[U, V].map(
      (t) => ["HolomorphicExpression", ["Ln", sub(1, t)], "x"] as F,
    ),
  );
  const L = (k: F): F =>
    k === 0
      ? div(sub(["Ln", sub(1, U)], ["Ln", sub(1, V)]), 2)
      : div(
          sub(["PolyLog", add(1, k), V], ["PolyLog", add(1, k), U]),
          mul(2, pow(rate, k)),
        );
  let bound = "logIndex";
  while (params.includes(bound)) bound += "A";
  function term(j: F, k: F): F {
    const fac =
      typeof m === "number" && typeof k === "number"
        ? Array.from({ length: m - k }, (_, i) => m - i).reduce(
            (a, b) => a * b,
            1,
          )
        : div(["Factorial", m], ["Factorial", k]);
    return mul(mul(mul(pow(mul(-1, g), j), fac), pow(W, k)), L(add(j, 1)));
  }
  let ladder: F = 0;
  if (typeof m === "number" && m <= 12) {
    for (let j = 0; j <= m; j++) ladder = add(ladder, term(j, m - j));
  } else ladder = ["Sum", term(bound, sub(m, bound)), ["Limits", bound, 0, m]];
  const value = add(
    mul(div(pow(W, add(m, 1)), mul(g, add(m, 1))), sub(A, L(0))),
    ladder,
  );
  const premises = guards.map((f, i) => ({
    id: "log-ladder-" + i,
    expression: mathExpression(f),
  }));
  return {
    method: "integrate polynomial moments of two exponential logarithms",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess: (candidate: F): Verdict =>
      JSON.stringify(candidate) === JSON.stringify(value)
        ? {
            status: "proven",
            used: premises.map((v) => v.id),
            reason:
              "For h=(p+qz)/(r+sz), both inverse derivatives equal h′/(1−h²). Factoring 1±h shows A−(log(1−U)−log(1−V))/2 is constant on each declared sheet. As z′=rate·z, successive polylog orders divided by rate have the preceding derivative. The finite polynomial integration-by-parts sum telescopes, including the component constant.",
            artifact: {
              p,
              q,
              r,
              s,
              rate,
              degree: m,
              weight: W,
              logArguments: [U, V],
            },
          }
        : {
            status: "unchecked",
            reason:
              "The proposed ladder differs from the checked coefficients.",
            open: ["mobius_inverse_moment"],
          },
  };
}
