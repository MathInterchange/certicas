import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const pos = (v: F): F => ["Greater", v, 0],
  pow = (v: F, n: F): F => (n === 1 ? v : ["Power", v, n]);
const choose = (v: F, zero: F, other: F): F =>
  typeof v === "number"
    ? v === 0
      ? zero
      : other
    : ["Which", ["Equal", v, 0], zero, "True", other];
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
export function nestedLogMoment(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  const strip = (f: F, op: string, unit: F): [F, F] => {
    if (typeof f === "object" && f[0] === op && f.length === 3) {
      if (scalar(f[1])) return [f[1], f[2]];
      if (scalar(f[2])) return [f[2], f[1]];
    }
    return [unit, f];
  };
  const power = (v: F): [F, F] =>
    typeof v === "object" && v[0] === "Power" && v.length === 3 && scalar(v[2])
      ? [v[1], v[2]]
      : [v, 1];
  function monomial(v: F) {
    const [base, m] = power(v),
      [k, x] = strip(base, "Multiply", 1);
    if (x === "x") return { k, m };
  }
  let term = input,
    weight: F = 1,
    m: F = 0,
    scale: F = 1;
  if (
    typeof input === "object" &&
    input[0] === "Multiply" &&
    input.length === 3
  ) {
    for (const [w, f] of [
      [input[1], input[2]],
      [input[2], input[1]],
    ]) {
      const h = monomial(w);
      if (!h) continue;
      m = h.m;
      scale = h.k;
      weight = pow(scale, m);
      term = f;
      break;
    }
  }
  const [a, s] = strip(term, "Add", 0),
    [b, outer] = strip(s, "Multiply", 1);
  if (typeof outer !== "object" || outer.length !== 2 || outer[0] !== "Ln")
    return;
  const [c, core] = strip(outer[1], "Multiply", 1),
    [u, p] = power(core);
  if (typeof u !== "object" || u[0] !== "Ln" || u.length !== 2) return;
  const [d, mon] = strip(u[1], "Multiply", 1),
    [x, n] = power(mon);
  if (x !== "x") return;
  const h = add(m, 1),
    v = mul(div(h, n), u),
    full = add(a, mul(b, outer));
  // d(log(U²)/2 − Ein(−v)) = exp(v) dU/U on either half-plane.
  const ei = sub(div(["Ln", pow(u, 2)], 2), ["Ein", mul(-1, v)]);
  const value = mul(
    weight,
    choose(
      h,
      div(mul(u, sub(full, mul(b, p))), n),
      div(
        sub(
          mul(pow("x", h), full),
          mul(mul(b, p), mul(pow(d, div(mul(-1, h), n)), ei)),
        ),
        h,
      ),
    ),
  );
  const conditions: F[] = [
    pos(["Re", "x"]),
    ["Less", ["Abs", mul(n, ["Im", ["Ln", "x"]])], "Pi"],
    ["NotEqual", ["Re", u], 0],
    ["Or", ["Element", p, "Integers"], pos(["Re", u])],
    pos(["Re", outer[1]]),
  ];
  if (typeof n !== "number") conditions.push(["NotEqual", n, 0]);
  else if (n === 0) return;
  for (const k of [scale, c, d]) {
    if (typeof k !== "number") conditions.push(pos(k));
    else if (k <= 0) return;
  }
  const premises = conditions.map((g, i) => ({
    id: "nested-log-" + i,
    expression: mathExpression(g),
  }));
  return {
    method: "integrate a nested logarithm by parts in its inner log coordinate",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["nested_log_coordinate"],
          reason:
            "The submitted inner logarithm or exponential moment differs.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "The logarithmic coordinate U has derivative n/x. Differentiating the outer logarithm leaves p dU/U. Integration by parts leaves exp(hU/n)/U, whose primitive is log(U²)/2−Ein(−hU/n) on either component. When h=0 the substitution gives U times the adjusted logarithm directly.",
        artifact: {
          innerLog: u,
          monomialDegree: m,
          logarithmOrder: p,
          nonElementarity:
            "When h, b, p and n are nonzero, rational R solving R′+(h/n)R=1/U would be required by Liouville’s exponential criterion. A pole at zero differentiates to at least a double pole; without a pole the left side is regular.",
        },
      };
    },
  };
}
