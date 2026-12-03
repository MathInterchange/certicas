import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  plusF as add,
  timesF as mul,
  minusF as sub,
  overF as div,
} from "./laurent-poles.ts";
import { polynomialEuler } from "./polynomial-euler.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
function* axes(f: F): Generator<F> {
  if (typeof f !== "object") return;
  if (f[0] === "Power" && f[1] === "x" && typeof f[2] !== "number") yield f[2];
  if (f[0] === "Sqrt" && f[1] === "x") yield ["Divide", 1, 2];
  for (const c of f.slice(1)) yield* axes(c);
}
export function eulerPowerCoordinate(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    seen = new Set<string>();
  const scalar = (f: F) => {
    const a = expand(ring, f);
    return a && a.terms.every(([v]) => !v[0]) ? a : undefined;
  };
  for (const n of axes(input)) {
    const N = scalar(n),
      key = JSON.stringify(n);
    if (!N || !N.terms.length || seen.has(key)) continue;
    seen.add(key);
    const names = new Map<string, F>(),
      guards: F[] = [
        ["Greater", ["Re", "x"], 0],
        ["NotEqual", n, 0],
        ["Less", ["Abs", mul(n, ["Im", ["Ln", "x"]])], div("Pi", 2)],
      ];
    const symbol = (s: F) => {
      let name = "eulerOrder";
      while (parameters.includes(name) || names.has(name)) name += "A";
      names.set(name, s);
      return name;
    };
    const coord: F = ["Power", "x", n];
    const power = (k: F): F => {
      const K = scalar(k)!;
      for (let j = 1; j <= 8; j++)
        if (!K.sub(N.scale([BigInt(j), 1n])).terms.length)
          return j === 1 ? "x" : ["Power", "x", j];
      return ["Power", "x", symbol(div(k, n))];
    };
    function transform(f: F): F {
      if (f === "x") return power(1);
      if (typeof f !== "object") return f;
      if (f[0] === "Power" && f[1] === "x" && scalar(f[2])) return power(f[2]);
      if (f[0] === "Sqrt" && f[1] === "x") return power(div(1, 2));
      if (
        f[0] === "Power" &&
        typeof f[1] === "object" &&
        f[1][0] === "Multiply" &&
        scalar(f[2])
      ) {
        const [a, b] = f[1].slice(1),
          c = a === "x" ? b : b === "x" ? a : undefined;
        if (c !== undefined && scalar(c)) {
          guards.push(["Greater", c, 0]);
          return mul(["Power", c, f[2]], power(f[2]));
        }
      }
      return [f[0], ...f.slice(1).map(transform)];
    }
    const body = transform(input),
      j = symbol(sub(div(1, n), 1));
    const inner = polynomialEuler(mul(["Power", "x", j], body), [
      ...parameters,
      ...names.keys(),
    ]);
    if (!inner) continue;
    const primitive = inner.value(),
      proof = inner.assess(primitive);
    if (proof.status !== "proven") continue;
    function restore(f: F): F {
      if (f === "x") return coord;
      if (typeof f === "string") return names.get(f) ?? f;
      return typeof f !== "object" ? f : [f[0], ...f.slice(1).map(restore)];
    }
    const value = div(restore(primitive), n);
    for (const p of inner.premises)
      guards.push(restore(JSON.parse(p.expression.source.text)));
    const premises = [
      ...new Map(guards.map((g) => [JSON.stringify(g), g])).values(),
    ].map((g, i) => ({
      id: "euler-power-" + i,
      expression: mathExpression(g),
    }));
    return {
      method: "integrate polynomial blocks in a common power coordinate",
      complexVariable: inner.complexVariable,
      premises,
      value: () => structuredClone(value),
      assess(f: F): Verdict {
        if (!same(f, value))
          return {
            status: "unchecked",
            open: ["power_coordinate_and_jacobian"],
            reason:
              "The order, coefficient blocks or restored coordinate differ from the checked substitution.",
          };
        return {
          status: "proven",
          used: premises.map((p) => p.id),
          reason:
            "On the stated branch log(x^n)=n log(x). Thus x^k becomes t^(k/n), and dx=t^(1/n−1)dt/n. The grouped Euler moment checks the transformed differential. Composing with t=x^n and restoring its Jacobian gives the source.",
          artifact: {
            coordinate: coord,
            substitutions: Object.fromEntries(names),
            inner: proof.artifact,
          },
        };
      },
    };
  }
}
