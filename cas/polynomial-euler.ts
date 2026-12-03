// Euler F_D with equal parameters grouped by the polynomial whose roots supply its arguments.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  coefficients,
  degree,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { scalar as rational } from "./local-limits.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const I: F = "ImaginaryUnit";
const start: F = ["Divide", 1, 8];
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const pow = (v: F, p: F): F => (p === 1 ? v : ["Power", v, p]);
type Direction = { constant: F; weights: Map<number, F> };
const constant = (c: F): Direction => ({ constant: c, weights: new Map() });
function scaled(d: Direction, s: F): Direction {
  return {
    constant: mul(s, d.constant),
    weights: new Map([...d.weights].map(([i, v]) => [i, mul(s, v)])),
  };
}
function sum(d: Direction, e: Direction): Direction {
  const weights = new Map(d.weights);
  for (const [i, v] of e.weights) weights.set(i, add(weights.get(i) ?? 0, v));
  return { constant: add(d.constant, e.constant), weights };
}

export function polynomialEuler(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters, I as string], "lex");
  const factors: { coeffs: F[]; order: F }[] = [],
    byKey = new Map<string, number>();
  const guards = new Map<string, F>(),
    directions: { order: F; d: Direction }[] = [];
  const guard = (g: F) => guards.set(JSON.stringify(g), g);
  const inverseLogFactors = new Set<number>();
  let prefactor: F = 1;
  const scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  function register(f: F) {
    const p = expand(ring, f);
    if (!p || degree(p) < 1 || degree(p) > 8) return;
    const c = coefficients(p);
    if (!c) return;
    const key = JSON.stringify(c),
      found = byKey.get(key);
    if (found !== undefined) return found;
    const i = factors.length;
    factors.push({ coeffs: c, order: 0 });
    byKey.set(key, i);

    return i;
  }
  function logPolynomial(f: F): Direction | undefined {
    const i = register(f);
    if (i !== undefined) return { constant: 0, weights: new Map([[i, 1]]) };
    if (scalar(f)) {
      if (typeof f === "number" && f <= 0) return;
      if (typeof f !== "number") guard(["Greater", f, 0]);
      return constant(["Ln", f]);
    }
  }
  function linearLogs(f: F): Direction | undefined {
    if (typeof f !== "object") return;
    const [op, u, v] = f;
    if (op === "Ln" && f.length === 2) return logPolynomial(u);
    if (
      (op === "Arctan" || op === "Arctanh" || op === "Arccot") &&
      f.length === 2
    ) {
      const circular = op !== "Arctanh",
        z = circular ? mul(I, u) : u;
      const a = logPolynomial(add(1, z)),
        b = logPolynomial(sub(1, z));
      if (!a || !b) return;
      for (const i of [...a.weights.keys(), ...b.weights.keys()])
        inverseLogFactors.add(i);
      const d = scaled(
        sum(a, scaled(b, -1)),
        circular ? div(1, mul(2, I)) : div(1, 2),
      );
      if (op !== "Arccot") return d;
      guard(["Greater", ["Re", u], 0]);
      return sum(constant(div("Pi", 2)), scaled(d, -1));
    }
    if (
      f.length === 3 &&
      (op === "Add" || op === "Subtract" || op === "Multiply")
    ) {
      if (op === "Multiply") {
        for (const [k, h] of [
          [u, v],
          [v, u],
        ])
          if (scalar(k)) {
            const d = linearLogs(h);
            if (d) return scaled(d, k);
          }
      } else {
        const a = scalar(u) ? constant(u) : linearLogs(u),
          b = scalar(v) ? constant(v) : linearLogs(v);
        if (a && b) return sum(a, op === "Add" ? b : scaled(b, -1));
      }
    }
  }
  function collect(f: F, order: F): boolean {
    const k = rational(order),
      integer = !!k && k[0] % k[1] === 0n;
    if (typeof f === "object") {
      const [op, u, v] = f;
      if (integer && (op === "Multiply" || op === "Divide") && f.length >= 3) {
        if (op === "Divide" && f.length !== 3) return false;
        if (op === "Divide" && k![0] <= 0n) guard(["NotEqual", v, 0]);
        return f
          .slice(1)
          .every((a, i) =>
            collect(a, op === "Divide" && i === 1 ? mul(-1, order) : order),
          );
      }
      if (
        integer &&
        ((op === "Sqrt" && f.length === 2) ||
          (op === "Power" && f.length === 3 && scalar(v)))
      ) {
        if (k![0] <= 0n) guard(["NotEqual", u, 0]);
        return collect(u, op === "Sqrt" ? div(order, 2) : mul(order, v));
      }
      if (op === "Exp" && f.length === 2 && integer) {
        const d = linearLogs(u);
        if (!d) return false;
        prefactor = mul(prefactor, ["Exp", mul(order, d.constant)]);
        for (const [i, w] of d.weights)
          factors[i].order = add(factors[i].order, mul(w, order));
        return true;
      }
    }
    const p = register(f);
    if (p !== undefined) {
      factors[p].order = add(factors[p].order, order);
      return true;
    }
    if (scalar(f)) {
      if (typeof f === "number" && f <= 0 && !integer) return false;
      if (!integer) guard(["Greater", f, 0]);
      else if (k![0] <= 0n) guard(["NotEqual", f, 0]);
      prefactor = mul(prefactor, pow(f, order));
      return true;
    }
    const d = linearLogs(f);
    if (!d || !d.weights.size) return false;
    if (k && (!integer || k[0] < 0n)) return false;
    if (!k)
      guard([
        "And",
        ["Element", order, "Integers"],
        ["GreaterEqual", order, 0],
      ]);
    directions.push({ order, d });
    return true;
  }
  if (
    !collect(input, 1) ||
    !factors.length ||
    factors.length > 12 ||
    directions.length > 5
  )
    return;
  let complexVariable = true,
    integerReflection = false;
  for (const [i, f] of factors.entries()) {
    const at = f.coeffs.reduceRight<F>((a, c) => add(c, mul(start, a)), 0),
      known = rational(at);
    if (known && known[0] === 0n) return;
    if (known && known[0] < 0n) {
      if (inverseLogFactors.has(i)) return;
      if (JSON.stringify(f.coeffs).includes('"ImaginaryUnit"')) return;
      const q = rational(f.order);
      const integerPower = q && q[0] % q[1] === 0n;
      const logarithmic = directions.some(({ d }) => d.weights.has(i));
      if (!integerPower || logarithmic) complexVariable = false;
      else integerReflection = true;
      f.coeffs = f.coeffs.map((c) => mul(-1, c));
      const jump = mul(I, "Pi");
      prefactor = mul(
        prefactor,
        q && q[0] % q[1] === 0n
          ? (q[0] / q[1]) % 2n === 0n
            ? 1
            : -1
          : ["Exp", mul(jump, f.order)],
      );
      for (const { d } of directions)
        d.constant = add(d.constant, mul(d.weights.get(i) ?? 0, jump));
    }
    guard(["EulerPolynomialChart", ["List", ...f.coeffs], start, "x"]);
  }
  const value = mul(
    prefactor,
    mul(sub("x", start), [
      "PolynomialLauricellaMoment",
      ["List", ...factors.map((f) => ["List", ...f.coeffs] as F)],
      ["List", ...factors.map((f) => f.order)],
      [
        "List",
        ...directions.map(({ order, d }): F => [
          "List",
          order,
          d.constant,
          ["List", ...factors.map((_, i) => d.weights.get(i) ?? 0)],
        ]),
      ],
      start,
      "x",
    ]),
  );
  const premises = [...guards.values()].map((g, i) => ({
    id: "euler-chart-" + i,
    expression: mathExpression(g),
  }));
  return {
    method:
      "integrate polynomial powers and inverse-function logarithms by grouped Lauricella moments",
    complexVariable,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      if (JSON.stringify(v) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["polynomial_euler_parameters"],
          reason:
            "The coefficient blocks, powers, log directions or anchor differ from the derived primitive.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Each coefficient block represents the polynomial on the segment from its fixed anchor. Factoring its normalization into linear factors gives the grouped parameters of Euler’s F_D(1;b;2;z). Mixed parameter derivatives insert the recorded powers of linear combinations of logarithms. The open right half-plane charts identify principal logarithms throughout the segment, including the two logarithms of each principal inverse. " +
          (integerReflection
            ? "A reflected polynomial at integer order uses exact parity. A principal noninteger power or logarithm of a reflected polynomial uses the negative real component and adds iπ. "
            : "A reflected real polynomial uses the real axis and adds iπ to its logarithm on its negative component. ") +
          "Differentiating the anchored Euler primitive at its endpoint recovers the original product.",
        artifact: {
          anchor: start,
          polynomialDegrees: factors.map((f) => f.coeffs.length - 1),
          logarithmicOrders: directions.map((d) => d.order),
        },
      };
    },
  };
}
