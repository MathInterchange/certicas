// Expose polynomial Euler factors while tracking the principal logarithms explicitly.
import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import {
  rationalFraction,
  plusF as add,
  minusF as sub,
  timesF as mul,
} from "./laurent-poles.ts";
import { polynomialEuler } from "./polynomial-euler.ts";
import { eulerPowerCoordinate } from "./euler-power-coordinate.ts";
import { mathExpression } from "./mathjson.ts";

const is = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
const variable = (f: F): boolean =>
  f === "x" || (typeof f === "object" && f.slice(1).some(variable));
const right = (u: F): F => ["Greater", ["Re", u], 0];
const strip = (u: F): F => ["Less", ["Abs", ["Im", u]], "Pi"];
const log = (u: F): F => (u === 1 ? 0 : ["Ln", u]);

export function eulerLogChart(
  input: F,
  parameters: readonly string[],
  rationalChart = false,
) {
  const ring = new SparseRing(
      ["x", ...parameters, ...(rationalChart ? ["ImaginaryUnit"] : [])],
      "lex",
    ),
    guards = new Map<string, F>(),
    constants = new Map<string, F>();
  const guard = (g: F) => guards.set(JSON.stringify(g), g);
  let changed = false;
  function logRational(u: F): F | undefined {
    if (expand(ring, u)) {
      guard(right(u));
      return log(u);
    }
    const frac = rationalFraction(u, ring, guards);
    if (!frac) {
      guard(right(u));
      return log(u);
    }
    const N = polynomialFormula(frac[0]),
      D = polynomialFormula(frac[1]);
    if (N === undefined || D === undefined || !D) return;
    guard(right(N));
    guard(right(D));
    return sub(log(N), log(D));
  }
  function splitLog(f: F): F | undefined {
    if (!is(f, "Multiply") || f.length !== 3) return;
    const scale = variable(f[1]) ? f[2] : f[1],
      h = variable(f[1]) ? f[1] : f[2];
    if (variable(scale) || !is(h, "Power") || h.length !== 3 || variable(h[2]))
      return;
    const inner = logRational(h[1]);
    if (inner === undefined) return;
    guard(["Greater", scale, 0]);
    const s = mul(h[2], inner);
    guard(strip(s));
    changed = true;
    return add(log(scale), s);
  }
  function flatten(f: F): F {
    if (typeof f !== "object") return f;
    if (rationalChart && is(f, "Sqrt") && f.length === 2)
      return flatten(["Power", f[1], ["Divide", 1, 2]]);
    if (
      rationalChart &&
      ["Add", "Subtract"].includes(f[0]) &&
      !expand(ring, f)
    ) {
      const holes = new Map<string, F>(),
        q = rationalFraction(f, ring, holes);
      if (q) {
        const N = polynomialFormula(q[0]),
          D = polynomialFormula(q[1]);
        if (N !== undefined && D !== undefined && D !== 1 && D !== 0) {
          for (const g of holes.values()) guard(g);
          changed = true;
          return ["Divide", N, D];
        }
      }
    }
    if (is(f, "Ln") && f.length === 2) {
      const ln = splitLog(f[1]);
      if (ln !== undefined) return ln;
      if (
        rationalChart &&
        !expand(ring, f[1]) &&
        rationalFraction(f[1], ring, new Map())
      ) {
        const q = logRational(f[1]);
        if (q !== undefined) {
          changed = true;
          return q;
        }
      }
    }
    if (is(f, "Power") && f.length === 3 && !variable(f[2]) && variable(f[1])) {
      const h = f[1],
        p = f[2];
      if (!expand(ring, h)) {
        const holes = new Map<string, F>(),
          frac = rationalFraction(h, ring, holes);
        if (frac) {
          const n = polynomialFormula(frac[0]),
            d = polynomialFormula(frac[1]);
          if (n !== undefined && d !== undefined && d !== 1 && d !== 0) {
            changed = true;
            for (const g of holes.values()) guard(g);
            guard(right(n));
            guard(right(d));
            return mul(["Power", n, p], ["Power", d, mul(-1, p)]);
          }
        }
        if (is(h, "Multiply")) {
          const factors: F[] = [];
          function collect(v: F) {
            if (is(v, "Multiply")) v.slice(1).forEach(collect);
            else factors.push(v);
          }
          collect(h);
          if (
            factors.every(
              (q) =>
                !variable(q) ||
                (is(q, "Power") &&
                  q.length === 3 &&
                  !variable(q[2]) &&
                  !!expand(ring, q[1])),
            )
          ) {
            let logs: F = 0,
              product: F = 1;
            for (const q of factors) {
              const [base, k] =
                is(q, "Power") && variable(q) ? [q[1], q[2]] : [q, 1];
              guard(right(base));
              logs = add(logs, mul(k, log(base)));
              product = mul(product, ["Power", base, mul(k, p)]);
            }
            guard(strip(logs));
            changed = true;
            return product;
          }
        }
      }
    }
    return [f[0], ...f.slice(1).map(flatten)];
  }
  const normalized = flatten(input);
  if (!changed) return;
  function nameConstants(f: F): F {
    if (typeof f !== "object") return f;
    if (!variable(f) && !expand(ring, f)) {
      let name = "eulerChartConstant";
      while (parameters.includes(name) || constants.has(name)) name += "A";
      constants.set(name, f);
      return name;
    }
    return [f[0], ...f.slice(1).map(nameConstants)];
  }
  const body = nameConstants(normalized),
    names = [...parameters, ...constants.keys()];
  const inner =
    polynomialEuler(body, names) ?? eulerPowerCoordinate(body, names);
  if (!inner) return;
  const raw = inner.value(),
    receipt = inner.assess(raw);
  if (receipt.status !== "proven") return;
  const restore = (f: F): F =>
    typeof f === "string"
      ? (constants.get(f) ?? f)
      : typeof f !== "object"
        ? f
        : [f[0], ...f.slice(1).map(restore)];
  const value = restore(raw);
  for (const g of inner.premises)
    guard(restore(JSON.parse(g.expression.source.text)));
  const premises = [
    ...new Map(
      [...guards.values()].map((g) => [JSON.stringify(g), g]),
    ).values(),
  ].map((g, i) => ({
    id: "principal-euler-" + i,
    expression: mathExpression(g),
  }));
  return {
    method:
      "reduce nested principal logarithms and rational powers to polynomial Euler factors",
    complexVariable: inner.complexVariable,
    premises,
    value: () => structuredClone(value),
    assess(candidate: F): Verdict {
      if (JSON.stringify(candidate) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["principal_euler_factorization"],
          reason: "The submitted Euler factors or logarithmic weights differ.",
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Numerator and denominator in the right half-plane have arguments whose difference is strictly between −π and π. Positive scalar multiplication preserves the principal argument. For nested powers the imaginary part of the unwrapped logarithm must also lie in this strip. These guards justify each logarithm and power identity before replaying the grouped Euler certificate.",
        artifact: { normalized, inner: receipt.artifact },
      };
    },
  };
}
