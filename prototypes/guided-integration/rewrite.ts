import { compileRules, type Rule, type Bindings } from "./matcher.ts";
import type { Expr } from "./expressions.ts";

type Rewrite = Rule & { replacement: (bindings: Bindings) => Expr };

// One user-visible step, outermost first and then left to right. Paths count
// operands from zero and exclude the operator name.
export function compileRewrites(
  rules: readonly Rewrite[],
  mode: "structural" | "scalar-ac" = "structural",
) {
  if (new Set(rules.map((r) => r.id)).size !== rules.length)
    throw Error("Duplicate rewrite rule id");
  const match = compileRules(rules, mode);
  const replacements = new Map(rules.map((r) => [r.id, r.replacement]));
  return (before: Expr, budget = 4000) => {
    type Hit = {
      rule: string;
      params: Record<string, Expr | readonly Expr[]>;
      path: number[];
      after: Expr;
    };
    let remaining = budget,
      complete = true;
    function visit(node: Expr, path: number[]): Hit | undefined {
      if (remaining <= 0) {
        complete = false;
        return;
      }
      const r = match(node, --remaining);
      remaining = r.remaining;
      const m = r.matches[0];
      if (m)
        return {
          rule: m.id,
          params: Object.fromEntries(m.bindings),
          path,
          after: replacements.get(m.id)!(m.bindings),
        };
      if (!r.complete) {
        complete = false;
        return;
      }
      if (typeof node !== "object") return;
      const [op, ...args] = node;
      for (const [i, child] of args.entries()) {
        const hit = visit(child, [...path, i]);
        if (hit) {
          args[i] = hit.after;
          return { ...hit, after: [op, ...args] };
        }
        if (!complete) return;
      }
    }
    const proposal = visit(before, []);
    return { proposal, complete };
  };
}

const v = { slot: "angle" },
  n = { slot: "power" };
export const suggestRewrite = compileRewrites(
  [
    {
      id: "trig.reserve_sine",
      pattern: ["Power", ["Sin", v], n],
      guard: (b) =>
        typeof b.get("power") === "number" &&
        Number(b.get("power")) >= 3 &&
        Number(b.get("power")) % 2 === 1,
      replacement: (b) => {
        const angle = b.get("angle") as Expr,
          k = (Number(b.get("power")) - 1) / 2;
        const square: Expr = ["Subtract", 1, ["Power", ["Cos", angle], 2]];
        return [
          "Multiply",
          ["Sin", angle],
          k === 1 ? square : ["Power", square, k],
        ];
      },
    },
    {
      id: "algebra.multiply_one",
      pattern: ["Multiply", 1, v],
      replacement: (b) => b.get("angle") as Expr,
    },
  ],
  "scalar-ac",
);
