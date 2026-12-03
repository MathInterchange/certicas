import { resultantFormula } from "./elimination.ts";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing, nonzeroPoint } from "./sparse.ts";
import type { Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  plus,
  times,
  zero,
  one,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
function isFormula(v: unknown): v is Formula {
  return (
    typeof v === "string" ||
    Number.isSafeInteger(v) ||
    (Array.isArray(v) &&
      typeof v[0] === "string" &&
      v.slice(1).every(isFormula))
  );
}
function symbols(f: Formula, set = new Set<string>()) {
  if (typeof f === "string") set.add(f);
  else if (typeof f === "object" && Array.isArray(f))
    f.slice(1).forEach((z) => symbols(z, set));
  return set;
}
function evaluate(f: Formula, cofactor: boolean): Formula | undefined {
  if (typeof f !== "object" || f[0] !== "Resultant") return f;
  if (
    f.length !== 4 ||
    typeof f[3] !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(f[3])
  )
    return;
  const left = evaluate(f[1], cofactor),
    right = evaluate(f[2], cofactor),
    variable = f[3];
  if (left === undefined || right === undefined) return;
  const parameters = [...symbols(right, symbols(left))].filter(
    (v) => v !== variable,
  );
  if (parameters.some((v) => !/^[a-z][a-z0-9]*$/.test(v))) return;
  return resultantFormula(
    { kind: "Resultant", left, right, variable, parameters },
    cofactor,
  );
}
function prime(n: unknown): n is number {
  if (typeof n !== "number" || !Number.isSafeInteger(n) || n < 2 || n > 1000000)
    return false;
  for (let i = 2; i * i <= n; i++) if (n % i === 0) return false;
  return true;
}
function minimal(p: ReturnType<typeof expand>, v: unknown) {
  if (
    !p ||
    !v ||
    typeof v !== "object" ||
    !("operation" in v) ||
    v.operation !== "minimal_polynomial" ||
    !("number" in v) ||
    !("variable" in v) ||
    Object.keys(v).length !== 3 ||
    p.ring.variables.length !== 1 ||
    p.ring.variables[0] !== v.variable
  )
    return;
  const terms: unknown[] = [],
    f = translate(v.number);
  function collect(f: unknown) {
    if (Array.isArray(f) && f[0] === "Add" && f.length === 3) {
      collect(f[1]);
      collect(f[2]);
    } else terms.push(f);
  }
  collect(f);
  if (
    !terms.length ||
    terms.length > 5 ||
    !terms.every(
      (s) =>
        Array.isArray(s) && s.length === 2 && s[0] === "Sqrt" && prime(s[1]),
    )
  )
    return;
  const primes = terms.map((s) => (s as [string, number])[1]),
    degree = 2 ** primes.length;
  if (
    new Set(primes).size !== primes.length ||
    p.terms[0]?.[0][0] !== degree ||
    p.terms[0][1][0] !== p.terms[0][1][1]
  )
    return;
  // Bit k records the presence of sqrt(p_k); a repeated factor contributes p_k.
  const coeff = new Map(p.terms.map(([[k], q]) => [k, q]));
  let acc: Rational[] = Array(degree).fill(zero);
  for (let j = degree; j >= 0; j--) {
    const next: Rational[] = Array(degree).fill(zero);
    next[0] = coeff.get(j) ?? zero;
    for (const [mask, c] of acc.entries())
      if (c[0])
        for (const [i, p] of primes.entries()) {
          const bit = 1 << i,
            k = mask ^ bit;
          next[k] = plus(next[k], times(c, mask & bit ? [BigInt(p), 1n] : one));
        }
    acc = next;
  }
  if (acc.some((c) => c[0])) return;
  return { primes, conjugates: degree, annihilationResidual: 0 };
}
export function resultantRequest(source: Record<string, unknown>) {
  if (Object.keys(source).some((k) => !["command", "problem"].includes(k)))
    return;
  const cmd = translate(source.command);
  if (!isFormula(cmd) || typeof cmd !== "object" || cmd[0] !== "Resultant")
    return;
  try {
    const value = evaluate(cmd, false);
    if (value === undefined) return;
    const variables = [...free(cmd)],
      ring = new SparseRing(variables.length ? variables : ["Constant"], "lex");
    const result = expand(ring, value);
    const field =
      source.problem === undefined
        ? undefined
        : minimal(result, source.problem);
    if (source.problem !== undefined && !field) return;
    function assess(raw: Formula): Verdict {
      const expected = evaluate(cmd, true),
        expr = translate(raw);
      const candidate =
        isFormula(expr) && !symbols(expr).has("Constant") && expand(ring, expr);
      const checked = expected !== undefined && expand(ring, expected);
      if (!candidate || !checked)
        return {
          status: "unchecked",
          reason:
            "The submitted polynomial or an elimination step exceeds the supported polynomial fragment.",
          open: ["resultant_coefficients"],
        };
      const residual = candidate.sub(checked);
      if (residual.terms.length) {
        const point = nonzeroPoint(residual);
        delete point.Constant;
        return {
          status: "refuted",
          reason:
            "The candidate differs from the Sylvester determinant at the supplied assignment.",
          point,
          artifact: { residual: residual.toJSON() },
        };
      }
      return {
        status: "proven",
        reason: field
          ? "Signed cofactor expansions verify the elimination polynomial and exact substitution of the radical sum gives zero. The independent square classes of distinct primes allow every sign conjugation. Distinct signed sums in the multiquadratic basis attain the polynomial degree, proving minimality."
          : "Signed cofactor expansion verifies the exact Sylvester determinant at each elimination.",
        artifact: {
          polynomial: checked.toJSON(),
          ...(field && { multiquadratic: field }),
        },
      };
    }
    // Include all free parameters, even when a cancellation removes one in the answer.
    function free(f: Formula): Set<string> {
      if (typeof f === "object" && f[0] === "Resultant") {
        const names = new Set([...free(f[1]), ...free(f[2])]);
        names.delete(f[3] as string);
        return names;
      }
      return symbols(f);
    }
    return {
      value,
      assess,
      domains: Object.fromEntries([...free(cmd)].map((x) => [x, "complex"])),
      relation: field
        ? "minimal_polynomial_over_rationals"
        : "defined_and_equal",
    };
  } catch (e) {
    if (e instanceof RangeError) return;
    throw e;
  }
}
