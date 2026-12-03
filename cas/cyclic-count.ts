import { SparseRing, SparsePolynomial } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { scalar } from "./local-limits.ts";
import {
  parseIdealPolynomial,
  printPolynomial,
  proposeGroebner,
  verifyGroebner,
  type Ideal,
} from "./groebner.ts";
import { torusTraceRank } from "./torus-count.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function sums(vars: readonly string[]) {
  return vars
    .slice(1)
    .map((_, k) =>
      vars
        .map((_, i) =>
          Array.from(
            { length: k + 1 },
            (_, j) => vars[(i + j) % vars.length],
          ).join("*"),
        )
        .join("+"),
    );
}
function certificate(n: number) {
  const vars = ["a", "b", "c", "d", "e", "f"].slice(0, n);
  const ideal: Ideal = {
    order: "grevlex",
    characteristic: 0,
    variables: vars,
    polynomials: sums(vars),
  };
  const gb = proposeGroebner(ideal, 20_000_000);
  if (verifyGroebner(ideal, gb, 40_000_000).status !== "proven") return;
  const homogeneous = gb.basis.map((s) => parseIdealPolynomial(ideal, s));
  const consequences = new Set<string>();
  for (const p of homogeneous) {
    const divisor = vars.map((_, i) => Math.min(...p.terms.map(([v]) => v[i])));
    if (!divisor.some(Boolean)) continue;
    // Division by a monomial preserves the torus solutions. The original
    // equations are cyclic, so every rotation is also a necessary condition.
    const terms = p.terms.map(
      ([v, c]) => [v.map((e, i) => e - divisor[i]), c] as const,
    );
    for (let j = 0; j < n; j++) {
      const rotated = new SparsePolynomial(
        p.ring,
        terms.map(([v, c]) => [[...v.slice(j), ...v.slice(0, j)], c]),
      );
      consequences.add(printPolynomial(rotated));
    }
  }
  const extra = [...consequences]
    .sort((a, b) => a.length - b.length)
    .slice(0, 30);
  const chartRing = new SparseRing(vars.slice(0, -1), "grevlex");
  const chart: Ideal = {
    ...ideal,
    variables: chartRing.variables,
    polynomials: [
      ...homogeneous,
      ...extra.map((s) => parseIdealPolynomial(ideal, s)),
    ]
      .map((p) =>
        printPolynomial(
          new SparsePolynomial(
            chartRing,
            p.terms.map(([v, c]) => [v.slice(0, -1), c]),
          ),
        ),
      )
      .filter((s) => s !== "0"),
  };
  const chartBasis = proposeGroebner(chart, 20_000_000);
  if (verifyGroebner(chart, chartBasis, 40_000_000).status !== "proven") return;
  return {
    homogeneousBasis: gb,
    torusConsequences: extra,
    chartBasis,
    ...torusTraceRank(chart, chartBasis),
    liftsPerPoint: n,
  };
}
const checked = new Map<number, NonNullable<ReturnType<typeof certificate>>>();
export function cyclicCount(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "requiredForm", "premises"].includes(k),
    ) ||
    (source.requiredForm !== undefined &&
      source.requiredForm !== "number of all complex solutions") ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Length", 1) || !node(cmd[1], "Solve", 2)) return;
  const [, eqs, names] = cmd[1];
  if (!Array.isArray(names) || names[0] !== "List") return;
  const vars: unknown[] = Array.from(names as readonly Formula[]).slice(1);
  if (
    vars.length < 3 ||
    vars.length > 6 ||
    !vars.every(
      (v): v is string =>
        typeof v === "string" && /^[a-zA-Z][a-zA-Z0-9_]*$/.test(v),
    ) ||
    new Set(vars).size !== vars.length ||
    !node(eqs, "List", vars.length)
  )
    return;
  const domains = source.domains;
  if (
    !domains ||
    typeof domains !== "object" ||
    Object.keys(domains).length !== vars.length ||
    !vars.every((v) => Reflect.get(domains, v) === "complex")
  )
    return;
  const R = new SparseRing(vars, "grevlex"),
    I: Ideal = {
      order: "grevlex",
      characteristic: 0,
      variables: vars,
      polynomials: sums(vars),
    };
  for (const [i, text] of [...I.polynomials, vars.join("*")].entries()) {
    const eq = eqs[i + 1];
    if (!node(eq, "Equal", 2)) return;
    const rhs = scalar(eq[2]),
      lhs = expand(R, eq[1]);
    if (
      !rhs ||
      Boolean(rhs[0]) !== (i === vars.length - 1) ||
      !lhs ||
      printPolynomial(lhs) !== printPolynomial(parseIdealPolynomial(I, text))
    )
      return;
  }
  const n = vars.length;
  let proof = checked.get(n);
  if (!proof) {
    try {
      proof = certificate(n);
    } catch (error) {
      if (!(error instanceof RangeError)) throw error;
      return;
    }
    if (!proof) return;
    checked.set(n, proof);
  }
  const value = n * proof.torusPoints;
  const assess = (raw: unknown): Verdict =>
    raw === value
      ? {
          status: "proven",
          reason:
            "The homogeneous cyclic equations are invariant under scaling. On the nonzero-coordinate chart the added monomial divisions and rotations preserve the solution set. The weighted trace form counts its distinct torus points, and each has exactly n different lifts satisfying the nonzero product equation.",
          artifact: structuredClone(proof),
        }
      : {
          status: "unchecked",
          reason:
            "The proposed count does not equal the verified number of distinct complex lifts.",
          open: ["complete_complex_solution_count"],
        };
  return { value, assess };
}
