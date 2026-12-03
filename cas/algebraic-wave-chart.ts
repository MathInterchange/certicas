import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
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
import { waveTransport } from "./wave-series-component.ts";
import { mathExpression } from "./mathjson.ts";
const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
const containsX = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(containsX));
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const right = (u: F): F => ["Greater", ["Re", u], 0];
const nz = (u: F): F => ["NotEqual", u, 0];
const heads = [
  "Sin",
  "Cos",
  "Tan",
  "Cot",
  "Sec",
  "Csc",
  "Sinh",
  "Cosh",
  "Tanh",
  "Coth",
  "Sech",
  "Csch",
];

export function algebraicWaveChart(input: F, parameters: readonly string[]) {
  if (
    typeof input !== "object" ||
    input.length !== 3 ||
    !["Multiply", "Divide"].includes(input[0])
  )
    return;
  const wi =
      typeof input[1] === "object" && heads.includes(input[1][0]) ? 1 : 2,
    w = input[wi],
    weight = input[3 - wi];
  if (
    typeof w !== "object" ||
    !heads.includes(w[0]) ||
    w.length !== 2 ||
    (wi === 2 && input[0] === "Divide")
  )
    return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !containsX(f) && !!expand(ring, f);
  const coeff = (f: F, k: number) => {
    const a = expand(ring, f);
    if (!a || a.terms.some(([v]) => v[0] > k)) return;
    const cs = Array.from({ length: k + 1 }, (_, i) =>
      polynomialFormula(coefficientX(a, i)),
    );
    if (cs.every((v) => v !== undefined)) return cs as F[];
  };
  let t: F,
    amplitude: F,
    transformed: F,
    signature: string,
    phase = w[1],
    degreeName = "wavePowerOrder",
    special: F = 0;
  while (parameters.includes(degreeName)) degreeName += "A";
  const guards: F[] = [];
  const Q = coeff(phase, 2),
    W = coeff(weight, 1);
  if (Q && Q[2] !== 0 && W && input[0] === "Multiply") {
    const [a, b, c] = Q,
      [d, e] = W;
    const derivative = add(b, mul(mul(2, c), "x")),
      D = add(mul(b, b), mul(mul(4, c), sub("x", a)));
    t = phase;
    special = ["Divide", -1, 2];
    transformed = mul(["Power", D, degreeName], [w[0], "x"]);
    amplitude = add(d, mul(e, div(sub(["Sqrt", D], b), mul(2, c))));
    guards.push(
      nz(c),
      right(derivative),
      right(add(mul(b, b), mul(mul(4, c), sub(t, a)))),
    );
    signature = "invert a quadratic phase on its positive-slope sheet";
  } else {
    // Discover the affine power inside the phase, including reciprocal notation.
    let U: F | undefined, n: F | undefined;
    function convert(f: F): F {
      if (typeof f !== "object") return f;
      if (
        f.length === 3 &&
        f[0] === "Divide" &&
        is(f[2], "Power") &&
        scalar(f[1]) &&
        scalar(f[2][2]) &&
        coeff(f[2][1], 1)?.[1]
      ) {
        U = f[2][1];
        n = mul(-1, f[2][2]);
        return mul(f[1], "x");
      }
      if (
        f.length === 3 &&
        f[0] === "Power" &&
        scalar(f[2]) &&
        coeff(f[1], 1)?.[1]
      ) {
        U = f[1];
        n = f[2];
        return "x";
      }
      if (f.slice(1).some((ch) => ch === "x")) return "untransformed variable";
      return [f[0], ...f.slice(1).map(convert)];
    }
    const linear = convert(phase);
    if (U === undefined || n === undefined || !coeff(linear, 1)) return;
    // Reconstruct to reject a phase involving multiple distinct coordinates.
    const restore = (f: F): F =>
      f === "x"
        ? ["Power", U!, n!]
        : typeof f !== "object"
          ? f
          : [f[0], ...f.slice(1).map(restore)];
    function canonical(f: F): F {
      if (typeof f !== "object") return f;
      if (is(f, "Divide") && is(f[2], "Power") && scalar(f[1]))
        return mul(f[1], ["Power", f[2][1], mul(-1, f[2][2])]);
      return [f[0], ...f.slice(1).map(canonical)];
    }
    if (!same(canonical(phase), restore(linear))) return;
    const [u0, u1] = coeff(U, 1)!;
    const base = is(weight, "Power") ? weight[1] : weight,
      m = mul(
        input[0] === "Divide" ? -1 : 1,
        is(weight, "Power") ? weight[2] : 1,
      );
    const V = coeff(base, 1);
    if (!V || !scalar(m) || !V[1]) return;
    if (expand(ring, sub(mul(V[0], u1), mul(V[1], u0)))?.terms.length !== 0)
      return;
    const h = same(base, U) ? 1 : div(V[1], u1);
    special = sub(div(add(1, m), n), 1);
    t = ["Power", U, n];
    amplitude = div(["Power", h, m], mul(u1, n));
    transformed = mul(["Power", "x", degreeName], [w[0], linear]);
    guards.push(
      nz(u1),
      nz(n),
      right(U),
      ["Greater", h, 0],
      ["Less", ["Abs", mul(n, ["Im", ["Ln", U]])], div("Pi", 2)],
    );
    signature = "substitute a power of an affine coordinate";
  }
  const inner = waveTransport(
    transformed,
    [...parameters, degreeName],
    w[0].endsWith("h") ? "hyperbolic" : "circular",
    true,
  );
  if (!inner) return;
  const bare = inner.value(),
    receipt = inner.assess(bare);
  if (
    receipt.status !== "proven" ||
    !is(bare, "TaylorTransport") ||
    bare.length !== 8
  )
    return;
  const replace = (f: F): F =>
    f === degreeName
      ? special
      : typeof f !== "object"
        ? f
        : [f[0], ...f.slice(1).map(replace)];
  const apply = (f: F): F => ["Apply", ["Function", f, "x"], t];
  const value = apply(
    replace([
      bare[0],
      ...bare.slice(1, 4),
      mul(amplitude, bare[4]),
      ...bare.slice(5),
    ]),
  );
  for (const p of inner.premises)
    guards.push(apply(replace(JSON.parse(p.expression.source.text))));
  const premises = guards.map((g, i) => ({
    id: "algebraic-wave-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: signature,
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (!same(v, value))
        return {
          status: "unchecked",
          open: ["wave_inverse_coordinate_jacobian"],
          reason:
            "The inverse sheet, amplitude or transformed recurrence differs.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason: signature.startsWith("invert")
          ? "For t=a+bx+cx², (b+2cx)²=b²+4c(t−a). The positive-real-part derivative selects its principal square root. Dividing by that root gives dx/dt; substituting the inverse x in the affine weight gives the recorded amplitude. Its root is regular on the selected wave chart."
          : "For t=(u+vx)^n the argument guard makes Log(t)=n Log(u+vx). The affine weight is an exact positive multiple of u+vx, so its transformed exponent is (m+1)/n−1 with coefficient h^m/(vn). The wave recurrence in t checks the remaining differential.",
        artifact: { coordinate: t, amplitude, inner: receipt.artifact },
      };
    },
  };
}
