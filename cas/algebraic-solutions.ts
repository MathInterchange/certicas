import {
  numberValue,
  splitRationalRoots,
  type Formula,
} from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  one,
  plus,
  times,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const variable = (v: unknown): v is string =>
  typeof v === "string" && /^[a-z][a-z0-9]*$/.test(v);
const neg = ([n, d]: Rational): Rational => [-n, d];
const open = (id: string): Verdict => ({
  status: "unchecked",
  reason:
    "The proposed set has an unresolved solution or completeness obligation.",
  open: [id],
});
const container = (v: Formula): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && ["List", "Set"].includes(v[0]);
function lambert(eq: Formula, x: Formula, domain: unknown) {
  if (!variable(x) || domain !== "real" || !node(eq, "Equal", 2)) return;
  const lhs = node(eq[1], "Multiply", 2) ? eq[1] : eq[2],
    rhs = lhs === eq[1] ? eq[2] : eq[1];
  if (!node(lhs, "Multiply", 2)) return;
  const exponential = lhs[1] === x ? lhs[2] : lhs[2] === x ? lhs[1] : undefined;
  if (!node(exponential, "Exp", 1) || exponential[1] !== x) return;
  const a = scalar(rhs);
  if (!a || a[0] < 0n) return;
  const root: Formula = a[0] === 0n ? 0 : ["LambertW", numberValue(a)];
  function assess(raw: Formula): Verdict {
    const v = translate(raw);
    if (!container(v) || v.length !== 2) return open("exactly_one_real_root");
    const t = v[1];
    const argument = node(t, "LambertW", 1) ? scalar(t[1]) : undefined;
    if (
      !(argument && format(argument) === format(a!)) &&
      !(a![0] === 0n && scalar(t)?.[0] === 0n)
    )
      return open("principal_inverse_at_target");
    return {
      status: "proven",
      reason:
        "The sign of t exp(t) equals the sign of t. On the nonnegative real axis the derivative exp(t)(1+t) is strictly positive and the range is [0,∞). The defining inverse identity and this bijection certify the root and completeness.",
      artifact: {
        realRange: [0, "PositiveInfinity"],
        branch: 0,
        target: format(a!),
      },
    };
  }
  return { value: ["Set", root], assess, domains: { [x]: "real" } };
}
function symmetric(
  eq: Formula,
  variables: Formula,
  domains: Record<string, unknown>,
) {
  if (!node(variables, "List", 3) || !node(eq, "List", 3)) return;
  const names = variables.slice(1);
  if (
    !names.every(variable) ||
    new Set(names).size !== 3 ||
    names.some(
      (x) =>
        domains[x] !== undefined &&
        domains[x] !== "real" &&
        domains[x] !== "complex",
    )
  )
    return;
  const R = new SparseRing(names, "lex"),
    [x, y, z] = names.map((n) => R.generator(n));
  const es = [
    x.add(y).add(z),
    x.mul(y).add(y.mul(z)).add(z.mul(x)),
    x.mul(y).mul(z),
  ];
  const values: Array<Rational | undefined> = Array(3).fill(undefined);
  for (const row of eq.slice(1)) {
    if (!node(row, "Equal", 2)) return;
    const l = expand(R, row[1]),
      r = expand(R, row[2]);
    if (!l || !r) return;
    const p = l.sub(r),
      c = p.terms.find(([v]) => v.every((n) => n === 0))?.[1] ?? [0n, 1n];
    const positive = p.sub(R.constant(format(c))),
      negative = positive.scale([-1n, 1n]);
    const i = es.findIndex((q) => q.equals(positive) || q.equals(negative));
    if (i < 0 || values[i]) return;
    values[i] = es[i].equals(positive) ? neg(c) : c;
  }
  const [a, b, c] = values;
  if (!a || !b || !c) return;
  const coefficients = [neg(c), b, neg(a), one],
    { roots, rest } = splitRationalRoots(coefficients);
  if (rest.length !== 1) return;
  const solutions = new Map<string, Formula>();
  for (const p of roots)
    for (const q of roots)
      for (const r of roots) {
        if (
          format(plus(plus(p, q), r)) === format(a) &&
          format(plus(plus(times(p, q), times(q, r)), times(r, p))) ===
            format(b) &&
          format(times(times(p, q), r)) === format(c)
        ) {
          solutions.set([p, q, r].map(format).join(","), [
            "Tuple",
            ...[p, q, r].map(numberValue),
          ]);
        }
      }
  function assess(v: Formula): Verdict {
    const raw = translate(v);
    if (!container(raw)) return open("solution_tuples");
    const keys = new Set<string>();
    for (const t of raw.slice(1)) {
      if (!node(t, "Tuple", 3)) return open("solution_arity");
      const p = t.slice(1).map((u) => scalar(u));
      if (p.some((q) => !q)) return open("exact_coordinates");
      const k = p.map((q) => format(q!)).join(",");
      if (!solutions.has(k)) return open("elementary_symmetric_residuals");
      keys.add(k);
    }
    if (keys.size !== solutions.size) return open("all_distinct_orderings");
    return {
      status: "proven",
      reason:
        "Viète's identities place every solution coordinate among the roots of the monic cubic. Complete rational factorization leaves a constant cofactor. Exhaustive substitution of all ordered triples of these roots into the three symmetric equations yields precisely the submitted set.",
      artifact: {
        monicCubic: coefficients.map(format),
        roots: roots.map(format),
        distinctOrderedTriples: keys.size,
        coordinates: names,
      },
    };
  }
  return {
    value: ["Set", ...solutions.values()],
    assess,
    domains: Object.fromEntries(names.map((n) => [n, domains[n] ?? "complex"])),
  };
}
export function algebraicSolutions(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Solve", 2)) return;
  const d = source.domains === undefined ? {} : source.domains;
  if (!d || typeof d !== "object" || Array.isArray(d)) return;
  const domains = d as Record<string, unknown>,
    names = node(cmd[2], "List", 3) ? cmd[2].slice(1) : [cmd[2]];
  if (Object.keys(d).some((n) => !names.includes(n))) return;
  return (
    lambert(cmd[1], cmd[2], domains[String(cmd[2])]) ??
    symmetric(cmd[1], cmd[2], domains)
  );
}
