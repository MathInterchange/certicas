import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { scalar } from "./local-limits.ts";
import type { Formula } from "./logarithmic.ts";
import { rationalResult } from "./constant-value.ts";
import { translate } from "./normalize-mathjson.mjs";
import { cyclotomicCoefficients } from "./sparse-factor.ts";
import { gcd } from "../prototypes/integer-factorization/math.ts";
import {
  add,
  coefficients,
  format,
  plus,
  times,
  rational,
  one,
  zero,
  quotientRemainder,
  type Rational,
  type Polynomial,
} from "../prototypes/polynomial-factorization/polynomial.ts";
function circular(input: Formula) {
  const ring = new SparseRing(["P"], "lex"),
    atoms = new Map<string, Formula>([[JSON.stringify("Pi"), "P"]]);
  const waves = new Map<string, Rational>();
  let order = 4n;
  function collect(f: Formula): boolean {
    if (typeof f !== "object" || !Array.isArray(f)) return true;
    if ((f[0] === "Sin" || f[0] === "Cos") && f.length === 2) {
      const p = expand(ring, renameAtoms(f[1], atoms));
      if (!p || p.terms.some(([[i]]) => i !== 1)) return false;
      const a = p.terms[0]?.[1] ?? zero,
        turns = times(a, [1n, 2n]);
      order = (order / gcd(order, turns[1])) * turns[1];
      waves.set(JSON.stringify(f), turns);
      return order <= 64n;
    }
    return f.slice(1).every(collect);
  }
  if (!collect(input) || !waves.size) return;
  const L = Number(order),
    modulus = coefficients(cyclotomicCoefficients(L));
  const rem = (p: Polynomial) => quotientRemainder(p, modulus).remainder;
  function multiply(a: Polynomial, b: Polynomial) {
    const v: Polynomial = Array(L).fill(zero);
    for (const [i, c] of a.entries())
      if (c[0])
        for (const [j, d] of b.entries())
          if (d[0]) {
            const k = (i + j) % L;
            v[k] = plus(v[k], times(c, d));
          }
    return rem(coefficients(v.map(format)));
  }
  function read(f: Formula): Polynomial | undefined {
    const c = scalar(f);
    if (c) return [c];
    if (typeof f !== "object" || !Array.isArray(f)) return;
    const angle = waves.get(JSON.stringify(f));
    if (angle) {
      const k = Number(
        (((angle[0] * (order / angle[1])) % order) + order) % order,
      );
      const v: Polynomial = Array(L).fill(zero),
        shift = f[0] === "Sin" ? L / 4 : 0;
      // sin θ = -i(ζ^k-ζ^-k)/2 and i=ζ^(L/4).
      const i = (shift + k) % L,
        j = (shift + L - k) % L;
      v[i] = [f[0] === "Sin" ? -1n : 1n, 2n];
      v[j] = plus(v[j], [1n, 2n]);
      return rem(coefficients(v.map(format)));
    }
    const a = read(f[1]);
    if (!a) return;
    const neg = (p: Polynomial) => p.map(([n, d]): Rational => [-n, d]);
    if (f[0] === "Negate" && f.length === 2) return neg(a);
    if (f.length !== 3) return;
    const b = read(f[2]);
    if (!b) return;
    if (f[0] === "Add") return add(a, b);
    if (f[0] === "Subtract") return add(a, neg(b));
    if (f[0] === "Multiply") return multiply(a, b);
    if (f[0] === "Divide" && b.length === 1 && b[0][0])
      return a.map((c) => times(c, rational(b[0][1], b[0][0])));
    if (
      f[0] === "Power" &&
      typeof f[2] === "number" &&
      Number.isInteger(f[2]) &&
      f[2] >= 1 &&
      f[2] <= 32
    ) {
      let out: Polynomial = [one];
      for (let i = 0; i < f[2]; i++) out = multiply(out, a);
      return out;
    }
  }
  const p = read(input);
  if (p?.length === 1)
    return rationalResult(
      p[0],
      "The exact sine and cosine values are sums of powers of the primitive root exp(2πi/L). Reduction modulo its cyclotomic polynomial gives the submitted rational constant.",
      { order: L, cyclotomic: modulus.map(format), residue: format(p[0]) },
    );
}
// Write c + Σ k log(q) as c + log(Π q^k) for positive rational q and
// integral k. Carry the logarithm only until its argument equals one.
function logarithmic(input: Formula) {
  let constant = zero,
    product = one,
    seen = false;
  function collect(f: Formula, weight: bigint): boolean {
    const c = scalar(f);
    if (c) {
      constant = plus(constant, times([weight, 1n], c));
      return true;
    }
    if (typeof f !== "object" || !Array.isArray(f)) return false;
    if (f[0] === "Negate" && f.length === 2) return collect(f[1], -weight);
    if (f.length === 3 && (f[0] === "Add" || f[0] === "Subtract"))
      return (
        collect(f[1], weight) &&
        collect(f[2], f[0] === "Add" ? weight : -weight)
      );
    if (f[0] === "Multiply" && f.length === 3)
      for (const [a, b] of [
        [f[1], f[2]],
        [f[2], f[1]],
      ]) {
        const k = scalar(a);
        if (k?.[1] === 1n && k[0] * weight >= -64n && k[0] * weight <= 64n)
          return collect(b, k[0] * weight);
      }
    const isExp = f[0] === "Exp",
      arg = isExp ? f[1] : f;
    if (
      f.length !== 2 ||
      !Array.isArray(arg) ||
      arg.length !== 2 ||
      arg[0] !== "Ln"
    )
      return false;
    const q = scalar(arg[1]);
    if (!q || q[0] <= 0n) return false;
    seen = true;
    if (isExp) constant = plus(constant, times([weight, 1n], q));
    else {
      const [n, d] = weight < 0n ? [q[1], q[0]] : q,
        k = weight < 0n ? -weight : weight;
      product = times(product, rational(n ** k, d ** k));
    }
    return true;
  }
  if (collect(input, 1n) && seen && product[0] === product[1])
    return rationalResult(
      constant,
      "Real logarithms have strictly positive rational arguments. Integer-weighted log terms combine by the product law and exp(log(q)) equals q. The logarithm of the remaining unit vanishes.",
      { logarithmProduct: format(product), rationalPart: format(constant) },
    );
}
export function elementaryConstant(source: Record<string, unknown>) {
  if (Object.keys(source).some((k) => k !== "command")) return;
  const cmd = translate(source.command);
  if (!Array.isArray(cmd) || cmd.length !== 2 || cmd[0] !== "Simplify") return;
  return circular(cmd[1]) ?? logarithmic(cmd[1]);
}
