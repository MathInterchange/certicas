import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { waveTransport } from "./wave-series-component.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const waves = [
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
function* nodes(f: F): Generator<readonly [string, ...F[]]> {
  if (typeof f === "object") {
    yield f;
    for (const child of f.slice(1)) yield* nodes(child);
  }
}
export function monomialWavePullback(input: F, parameters: readonly string[]) {
  const wave = [...nodes(input)].find(
    (v) => waves.includes(v[0]) && v.length === 2,
  );
  if (!wave) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  const coord = [...nodes(wave[1])].find(
    (f) =>
      (f[0] === "Sqrt" && f[1] === "x") ||
      (f[0] === "Power" &&
        f[1] === "x" &&
        scalar(f[2]) &&
        f[2] !== 1 &&
        f[2] !== 0),
  );
  if (!coord) return;
  const n: F = coord[0] === "Sqrt" ? ["Divide", 1, 2] : coord[2];
  const guards: F[] = [
    ["Greater", ["Re", "x"], 0],
    ["Less", ["Abs", mul(n, ["Im", ["Ln", "x"]])], ["Divide", "Pi", 2]],
  ];
  if (typeof n !== "number") guards.push(["NotEqual", n, 0]);
  let m: F = 0,
    constant: F = 1,
    remaining: F = 1;
  function collect(f: F, sign: number): boolean {
    if (
      typeof f === "object" &&
      f.length === 3 &&
      (f[0] === "Multiply" || f[0] === "Divide")
    ) {
      if (f[0] === "Divide") guards.push(["NotEqual", f[2], 0]);
      return (
        collect(f[1], sign) && collect(f[2], f[0] === "Divide" ? -sign : sign)
      );
    }
    if (typeof f === "object" && f[0] === "Power" && f[2] === -1) {
      guards.push(["NotEqual", f[1], 0]);
      return collect(f[1], -sign);
    }
    const powered =
        typeof f === "object" &&
        f[0] === "Power" &&
        f.length === 3 &&
        scalar(f[2]),
      basis = powered ? f[1] : f,
      degree = powered ? f[2] : 1;
    let scale: F | undefined = basis === "x" ? 1 : undefined;
    if (
      typeof basis === "object" &&
      basis[0] === "Multiply" &&
      basis.length === 3
    )
      for (const [a, b] of [
        [basis[1], basis[2]],
        [basis[2], basis[1]],
      ])
        if (a === "x" && scalar(b)) scale = b;
    if (scale !== undefined) {
      if (scale !== 1) {
        guards.push(["Greater", scale, 0]);
        constant = mul(constant, ["Power", scale, mul(sign, degree)]);
      }
      m = add(m, mul(sign, degree));
      return true;
    }
    function substitute(v: F): F | undefined {
      if (same(v, coord!)) return "x";
      if (v === "x") return;
      if (typeof v !== "object") return v;
      const children = v.slice(1).map(substitute);
      return children.includes(undefined)
        ? undefined
        : [v[0], ...(children as F[])];
    }
    const t = substitute(f);
    if (t === undefined) return false;
    remaining = sign > 0 ? mul(remaining, t) : div(remaining, t);
    return true;
  }
  if (!collect(input, 1)) return;
  let index = "substitutionOrder";
  while (parameters.includes(index)) index += "A";
  const exponent = sub(div(add(1, m), n), 1);
  const differential = mul(["Power", "x", index], remaining);
  const inner = waveTransport(
    differential,
    [...parameters, index],
    wave[0].endsWith("h") ? "hyperbolic" : "circular",
    true,
  );
  if (!inner) return;
  function replace(f: F): F {
    if (f === index) return exponent;
    return typeof f !== "object" ? f : [f[0], ...f.slice(1).map(replace)];
  }
  const attach = (f: F): F => ["Apply", ["Function", f, "x"], coord];
  const body = inner.value(),
    proof = inner.assess(body);
  if (
    proof.status !== "proven" ||
    typeof body !== "object" ||
    body[0] !== "TaylorTransport"
  )
    return;
  const program = body.map((v, i) =>
    i === 4 ? mul(div(constant, n), replace(v)) : replace(v),
  );
  const value = attach(program as [string, ...F[]]);
  for (const p of inner.premises)
    guards.push(attach(replace(JSON.parse(p.expression.source.text))));
  const premises = [
    ...new Map(guards.map((v) => [JSON.stringify(v), v])).values(),
  ].map((f, i) => ({
    id: "monomial-wave-" + i,
    expression: mathExpression(f),
  }));
  return {
    method:
      "substitute the power coordinate in a trigonometric or hyperbolic phase",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (!same(v, value))
        return {
          status: "unchecked",
          open: ["wave_coordinate_identity"],
          reason:
            "The submitted inner program, coordinate or Jacobian differs.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "On the stated principal sheet t=x^n and log(t)=n log(x). Thus x^m dx becomes t^((m+1)/n−1) dt/n. The scaled monomials have positive scale. The inner coefficient receipt holds for every real order; specializing it and composing with the coordinate restores the original differential on the inverse image of the chart.",
        artifact: {
          coordinate: coord,
          transformedOrder: exponent,
          innerCertificate: proof.artifact ?? {},
        },
      };
    },
  };
}
