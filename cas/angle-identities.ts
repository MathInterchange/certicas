import { SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { rationalResult } from "./constant-value.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

type Rewrite = (f: Formula) => Formula | undefined;
// Only numeric leaves and the specifically translated atoms may enter the ring.
function replace(f: Formula, rule: Rewrite): Formula {
  const mapped = rule(f);
  if (mapped !== undefined) return mapped;
  if (typeof f === "number") return f;
  if (typeof f !== "object" || !Array.isArray(f)) return "UnknownAtom";
  return [f[0], ...f.slice(1).map((v) => replace(v, rule))];
}
function constantOnDomain(
  q: Rational,
  reason: string,
  artifact: unknown,
  x: string,
  witness: number,
  domain: string,
  used: string[] = [],
) {
  const result = rationalResult(q, reason, artifact);
  function assess(candidate: unknown): Verdict {
    const v = result.assess(candidate);
    if (v.status === "unchecked") return v;
    return {
      ...v,
      used,
      ...(v.status === "refuted" && {
        point: { [x]: { numerator: String(witness), denominator: "1" } },
      }),
    };
  }
  return { value: result.value, assess, domains: { [x]: domain } };
}
function waveQuotients(f: Formula) {
  const R = new SparseRing(["C"], "lex"),
    cosine = R.generator("C");
  const twiceCosine = cosine.scale([2n, 1n]);
  const denominators = new Set<string>();
  let variable: string | undefined;
  function quotient(v: Formula): Formula | undefined {
    if (!Array.isArray(v) || v[0] !== "Divide" || v.length !== 3) return;
    const [, a, b] = v;
    if (
      !Array.isArray(a) ||
      !Array.isArray(b) ||
      a.length !== 2 ||
      b.length !== 2 ||
      !["Sin", "Cos"].includes(a[0]) ||
      a[0] !== b[0] ||
      typeof b[1] !== "string" ||
      !/^[a-z][a-z0-9]*$/.test(b[1]) ||
      (variable && variable !== b[1])
    )
      return;
    const angle = a[1],
      x = b[1];
    if (!Array.isArray(angle) || angle[0] !== "Multiply" || angle.length !== 3)
      return;
    const n = angle[1] === x ? angle[2] : angle[2] === x ? angle[1] : undefined;
    if (typeof n !== "number" || !Number.isInteger(n) || n < 1 || n > 32)
      return;
    // sin(n x)/sin(x)=U_(n-1)(C); cos(n x)=T_n(C).
    const sine = a[0] === "Sin";
    let p = R.constant(sine ? 0 : 1),
      next = sine ? R.constant(1) : cosine;
    for (let i = 1; i < n; i++)
      [p, next] = [next, twiceCosine.mul(next).sub(p)];
    const reduced = sine ? next : next.quotient(cosine);
    if (!reduced) return;
    variable = x;
    denominators.add(a[0]);
    return polynomialFormula(reduced);
  }
  const p = expand(R, replace(f, quotient));
  if (!variable || !p || p.terms.some(([[i]]) => i !== 0)) return;
  return constantOnDomain(
    p.terms[0]?.[1] ?? zero,
    "The sine and cosine multiple-angle recurrences give a constant polynomial in cos(x) wherever the original denominators are nonzero.",
    {
      nonzero: [...denominators].map((h) => [h, variable]),
      reduced: p.toJSON(),
    },
    variable,
    1,
    "complex",
  );
}
// De Moivre's recurrence expresses both coordinates of an integer multiple
// in the two coordinates of the original angle, over the complex numbers.
function multipleAngleConstant(input: Formula) {
  const ring = new SparseRing(["S", "C"], "lex"),
    S = ring.generator("S"),
    C = ring.generator("C");
  let variable: string | undefined,
    multiple = false;
  const formula = replace(input, (f) => {
    if (
      typeof f !== "object" ||
      f.length !== 2 ||
      !["Sin", "Cos"].includes(f[0])
    )
      return;
    let angle = f[1],
      k = 1;
    if (
      typeof angle === "object" &&
      angle[0] === "Multiply" &&
      angle.length === 3
    ) {
      const [a, b] = angle.slice(1);
      const n = typeof a === "number" ? a : b;
      if (
        typeof n !== "number" ||
        !Number.isInteger(n) ||
        !n ||
        Math.abs(n) > 24
      )
        return;
      k = n;
      angle = typeof a === "number" ? b : a;
    }
    if (
      typeof angle !== "string" ||
      !/^[a-z][a-z0-9]*$/.test(angle) ||
      (variable && variable !== angle)
    )
      return;
    variable = angle;
    multiple ||= Math.abs(k) > 1;
    let re = ring.constant(1),
      im = ring.constant(0);
    for (let i = 0; i < Math.abs(k); i++)
      [re, im] = [re.mul(C).sub(im.mul(S)), im.mul(C).add(re.mul(S))];
    return polynomialFormula(
      f[0] === "Cos" ? re : im.scale([BigInt(Math.sign(k)), 1n]),
    );
  });
  const p = expand(ring, formula);
  if (!p || !variable || !multiple) return;
  const circle = ring.constant(1).sub(S.pow(2));
  let remainder = ring.constant(0);
  for (const [[s, c], q] of p.terms)
    remainder = remainder.add(
      S.pow(s)
        .mul(C.pow(c % 2))
        .mul(circle.pow(Math.floor(c / 2)))
        .scale(q),
    );
  if (remainder.terms.some(([e]) => e.some(Boolean))) return;
  return constantOnDomain(
    remainder.terms[0]?.[1] ?? zero,
    "The integer multiple-angle recurrence and the identity cos²(x)=1−sin²(x) reduce the expression to a constant for all complex arguments.",
    { angle: variable, remainder: remainder.toJSON() },
    variable,
    0,
    "complex",
  );
}
const pi = (k: number): Formula =>
  k === 0 ? 0 : k === 1 ? "Pi" : ["Multiply", k, "Pi"];
function piFactor(f: unknown) {
  if (f === 0) return 0;
  if (f === "Pi") return 1;
  if (
    Array.isArray(f) &&
    f[0] === "Multiply" &&
    f.length === 3 &&
    f[2] === "Pi" &&
    Number.isInteger(f[1]) &&
    Math.abs(f[1]) <= 32
  )
    return Number(f[1]);
}
function inverseBranch(f: Formula, source: Record<string, unknown>) {
  const bounds = source.premises,
    domains = source.domains;
  if (
    !Array.isArray(bounds) ||
    bounds.length !== 2 ||
    !domains ||
    typeof domains !== "object" ||
    Object.keys(domains).length !== 1
  )
    return;
  const [x] = Object.keys(domains);
  if (!/^[a-z][a-z0-9]*$/.test(x) || Object.values(domains)[0] !== "real")
    return;
  if (!bounds.every((b) => Array.isArray(b) && b.length === 3 && b[1] === x))
    return;
  const lo = bounds.find((b) => b[0] === "Greater"),
    hi = bounds.find((b) => b[0] === "Less");
  const k = piFactor(lo?.[2]),
    end = piFactor(hi?.[2]);
  if (k === undefined || end !== k + 1) return;
  const R = new SparseRing(["X", "P"], "lex"),
    odd = k % 2 !== 0;
  const principal: Formula = odd
    ? ["Subtract", ["Multiply", end, "P"], "X"]
    : ["Subtract", "X", ["Multiply", k, "P"]];
  let seen = false;
  const q = expand(
    R,
    replace(f, (v) => {
      if (v === x) return "X";
      if (v === "Pi") return "P";
      if (JSON.stringify(v) === JSON.stringify(["Arccos", ["Cos", x]])) {
        seen = true;
        return principal;
      }
    }),
  );
  if (!seen || !q || q.terms.some(([e]) => e.some(Boolean))) return;
  // 333/106 < π < 355/113 gives a strict interior integer for all supported k.
  const inside = Math.floor(k * (k < 0 ? 333 / 106 : 355 / 113)) + 1;
  if (inside >= end * (end < 0 ? 355 / 113 : 333 / 106)) return;
  return constantOnDomain(
    q.terms[0]?.[1] ?? zero,
    "Reflection and periodicity put the angle into the principal interval [0,π]. Injectivity of cosine there determines the inverse, and exact polynomial reduction gives the constant.",
    {
      branch: [pi(k), pi(end)],
      reflected: odd,
      principalAngle: polynomialFormula(expand(R, principal)!),
    },
    x,
    inside,
    "real",
    ["premise-1", "premise-2"],
  );
}
export function angleIdentity(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises"].includes(k),
    )
  )
    return;
  const cmd = translate(source.command);
  if (!Array.isArray(cmd) || cmd[0] !== "Simplify" || cmd.length !== 2) return;
  return source.domains === undefined && source.premises === undefined
    ? (waveQuotients(cmd[1]) ?? multipleAngleConstant(cmd[1]))
    : inverseBranch(cmd[1], source);
}
