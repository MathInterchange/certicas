// Polynomial moments of Si, Ci, Shi and Chi with a matching circular or hyperbolic wave.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const names: Record<string, string> = {
  SinIntegral: "Sin",
  CosIntegral: "Cos",
  SinhIntegral: "Sinh",
  CoshIntegral: "Cosh",
};
const dual: Record<string, string> = {
  Sin: "Cos",
  Cos: "Sin",
  Sinh: "Cosh",
  Cosh: "Sinh",
};
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
export function oscillatoryIntegralMoments(
  input: F,
  parameters: readonly string[],
) {
  const factors: F[] = [];
  function collect(v: F) {
    if (typeof v === "object" && v[0] === "Multiply" && v.length === 3) {
      collect(v[1]);
      collect(v[2]);
    } else factors.push(v);
  }
  collect(input);
  let degree = 0,
    kind = "",
    wave = "",
    p = 1,
    argument: F = 0,
    waveArgument: F = 0;
  for (const f of factors) {
    const powered = typeof f === "object" && f[0] === "Power" && f.length === 3;
    const base = powered ? f[1] : f,
      exponent = powered ? f[2] : 1;
    if (
      base === "x" &&
      typeof exponent === "number" &&
      Number.isSafeInteger(exponent) &&
      exponent >= 0
    ) {
      degree += exponent;
      continue;
    }
    if (typeof base !== "object" || base.length !== 2) return;
    if (
      Object.hasOwn(names, base[0]) &&
      kind === "" &&
      (exponent === 1 || exponent === 2)
    ) {
      kind = base[0];
      argument = base[1];
      p = exponent;
    } else if (Object.hasOwn(dual, base[0]) && wave === "" && exponent === 1) {
      wave = base[0];
      waveArgument = base[1];
    } else return;
  }
  if (
    degree > 12 ||
    !kind ||
    (p === 1 && !wave) ||
    (p === 2 && wave) ||
    (wave &&
      (wave.endsWith("h") !== names[kind].endsWith("h") ||
        !same(argument, waveArgument)))
  )
    return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    poly = expand(ring, argument);
  if (!poly || !poly.terms.length || poly.terms.some(([v]) => v[0] !== 1))
    return;
  const slope: F =
    argument === "x"
      ? 1
      : typeof argument === "object" &&
          argument[0] === "Multiply" &&
          argument[2] === "x"
        ? argument[1]
        : 0;
  if (slope === 0) return;
  const special: F = [kind, argument],
    D = names[kind],
    hyper = D.endsWith("h");
  function terms(n: number, head: string, b: F) {
    const entries: { c: F; n: number; head: string }[] = [];
    let c: F = 1;
    for (let i = n; i >= 0; i--) {
      const sign = head === "Sin" ? -1 : 1;
      c = div(mul(sign, c), b);
      head = dual[head];
      entries.push({ c, n: i, head });
      c = mul(-i, c);
    }
    return entries;
  }
  const twice = mul(2, argument);
  function doubled(n: number, head: string): F {
    if (n === -1) {
      if (!head) return ["Ln", "x"];
      const key = Object.keys(names).find((k) => names[k] === head)!;
      return [key, twice];
    }
    if (!head) return div(pow("x", n + 1), n + 1);
    return terms(n, head, mul(2, slope)).reduce(
      (acc, v) => add(acc, mul(v.c, mul(pow("x", v.n), [v.head, twice]))),
      0 as F,
    );
  }
  function product(n: number, s: string): F {
    if (s !== D) return div(doubled(n, hyper ? "Sinh" : "Sin"), 2);
    const even = doubled(n, hyper ? "Cosh" : "Cos"),
      constant = doubled(n, "");
    if (s === "Sin") return div(sub(constant, even), 2);
    if (s === "Sinh") return div(sub(even, constant), 2);
    return div(add(constant, even), 2);
  }
  let boundary: F = 0,
    residual: F = 0;
  for (const v of terms(degree, wave || D, slope)) {
    boundary = add(boundary, mul(v.c, mul(pow("x", v.n), [v.head, argument])));
    residual = add(residual, mul(v.c, product(v.n - 1, v.head)));
  }
  const one = sub(mul(boundary, special), residual);
  const value =
    p === 1
      ? one
      : div(
          sub(mul(pow("x", degree + 1), pow(special, 2)), mul(2, one)),
          degree + 1,
        );
  const premises = [
    {
      id: "regular-argument",
      expression: mathExpression(["Greater", ["Re", argument], 0]),
    },
    {
      id: "positive-abscissa",
      expression: mathExpression(["Greater", ["Re", "x"], 0]),
    },
  ];
  return {
    method:
      "integrate polynomial moments of a sine or cosine integral by parts",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (!same(v, value))
        return {
          status: "unchecked",
          open: ["wave_integral_recurrence"],
          reason:
            "The submitted boundary term or double-angle residual differs.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "Repeated integration by parts terminates on the polynomial wave weight. The special-function derivative is its matching wave divided by x. Product-to-sum identities at double the argument leave polynomial moments and a single sine or cosine integral at the reciprocal power. A squared special function uses one additional integration by parts.",
        artifact: {
          head: kind,
          order: degree,
          waveDerivative: D,
          boundary,
          residual,
        },
      };
    },
  };
}
