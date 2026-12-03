import type { Expr, Op } from "./expressions.ts";

export type Pattern =
  | number
  | string
  | { slot: string }
  | { rest: string }
  | readonly [Op, ...Pattern[]];
export type Bindings = ReadonlyMap<string, Expr | readonly Expr[]>;
export type Rule = {
  id: string;
  pattern: Pattern;
  guard?: (bindings: Bindings) => boolean;
};

const isNode = (p: Pattern): p is readonly [Op, ...Pattern[]] =>
  Array.isArray(p);

function flatten<T>(items: readonly T[], head: Op): T[] {
  return items.flatMap((value) =>
    Array.isArray(value) && value[0] === head
      ? flatten<T>(value.slice(1), head)
      : [value],
  );
}

class MatchLimit extends Error {}
// A rule has a fixed operator at its root. Only Add and Multiply are AC in this real-scalar fragment.
export function compileRules(
  rules: readonly Rule[],
  mode: "structural" | "scalar-ac" = "structural",
) {
  const isAC = (head: Op) =>
    mode === "scalar-ac" && (head === "Add" || head === "Multiply");
  function key(x: Expr): string {
    if (typeof x !== "object") return JSON.stringify(x);
    const [h, ...args] = x;
    const keys = isAC(h) ? flatten(args, h).map(key).sort() : args.map(key);
    return "[" + [JSON.stringify(h), ...keys].join(",") + "]";
  }
  type Entry = { index: number; rule: Rule };
  const byHead = new Map<Op, Map<string, Entry[]>>();
  // A fixed first operand on an ordered head provides a second dispatch key.
  const firstKey = (a: Pattern | undefined) =>
    isNodeValue(a)
      ? "head:" + a[0]
      : typeof a === "number" || typeof a === "string"
        ? "literal:" + JSON.stringify(a)
        : "*";
  function isNodeValue(
    a: Pattern | undefined,
  ): a is readonly [Op, ...Pattern[]] {
    return a !== undefined && isNode(a);
  }
  const validate = (p: Pattern) => {
    if (!isNode(p)) {
      if (
        typeof p === "object" &&
        !/^[a-zA-Z][a-zA-Z0-9_]*$/.test("slot" in p ? p.slot : p.rest)
      )
        throw Error("Invalid capture name");
      return;
    }
    const [h, ...args] = p;
    const operands = isAC(h) ? flatten(args, h) : args;
    const segments = operands.filter(
      (a) => typeof a === "object" && "rest" in a,
    );
    if (segments.length > 1 || (segments.length && !isAC(h)))
      throw Error("One rest capture is supported per AC node");
    for (const arg of args) validate(arg);
  };
  for (const [index, rule] of rules.entries()) {
    if (!isNode(rule.pattern))
      throw Error("Expected an operator at the pattern root");
    validate(rule.pattern);
    const head = rule.pattern[0];
    if (!byHead.has(head)) byHead.set(head, new Map());
    const buckets = byHead.get(head)!;
    const selector = isAC(head) ? "*" : firstKey(rule.pattern[1]);
    if (!buckets.has(selector)) buckets.set(selector, []);
    buckets.get(selector)!.push({ index, rule });
  }
  return (subject: Expr, budget = 4000) => {
    const matches: { id: string; bindings: Bindings }[] = [];
    if (!Number.isSafeInteger(budget) || budget < 0)
      throw RangeError("Expected a nonnegative match budget");
    let remaining = budget;
    const tick = () => {
      if (remaining <= 0) throw new MatchLimit();
      remaining--;
    };
    type Next = (bindings: Bindings) => boolean;
    function match(p: Pattern, x: Expr, b: Bindings, next: Next): boolean {
      tick();
      if (typeof p !== "object") return p === x && next(b);
      if ("slot" in p) {
        // Keep scalar and sequence names in separate namespaces.
        if (b.has(p.slot))
          return key(b.get(p.slot) as Expr) === key(x) && next(b);
        return next(new Map(b).set(p.slot, x));
      }
      if (!isNode(p) || typeof x !== "object" || p[0] !== x[0]) return false;
      const [head, ...patternArgs] = p,
        [, ...subjectArgs] = x;
      if (!isAC(head)) {
        const ordered = (i: number, bound: Bindings): boolean =>
          i === patternArgs.length
            ? next(bound)
            : match(patternArgs[i], subjectArgs[i], bound, (bb) =>
                ordered(i + 1, bb),
              );
        return patternArgs.length === subjectArgs.length && ordered(0, b);
      }
      const args = flatten(patternArgs, head);
      const rest = args.find((a) => typeof a === "object" && "rest" in a);
      const fixed = args.filter((a) => a !== rest);
      const operands = flatten(subjectArgs, head);
      if (
        fixed.length > operands.length ||
        (!rest && fixed.length !== operands.length)
      )
        return false;
      function assign(i: number, left: Expr[], bound: Bindings): boolean {
        tick();
        if (i === fixed.length) {
          if (!rest || typeof rest !== "object" || !("rest" in rest))
            return next(bound);
          const name = "..." + rest.rest;
          const sorted = [...left].sort((a, b) =>
            key(a) < key(b) ? -1 : key(a) > key(b) ? 1 : 0,
          );
          if (bound.has(name)) {
            const old = bound.get(name) as readonly Expr[];
            return (
              old.length === sorted.length &&
              old.every((v, i) => key(v) === key(sorted[i])) &&
              next(bound)
            );
          }
          return next(new Map(bound).set(name, sorted));
        }
        const tried = new Set<string>();
        return left.some((v, j) => {
          const signature = key(v);
          if (tried.has(signature)) return false;
          tried.add(signature);
          return match(fixed[i], v, bound, (bb) =>
            assign(
              i + 1,
              left.filter((_, k) => k !== j),
              bb,
            ),
          );
        });
      }
      return assign(0, operands, b);
    }
    const bucket =
      typeof subject === "object" ? byHead.get(subject[0]) : undefined;
    const selector =
      typeof subject === "object" && !isAC(subject[0])
        ? firstKey(subject[1])
        : "*";
    const candidates = [
      ...(bucket?.get("*") ?? []),
      ...(selector === "*" ? [] : (bucket?.get(selector) ?? [])),
    ].sort((a, b) => a.index - b.index);
    try {
      for (const { rule } of candidates)
        match(rule.pattern, subject, new Map(), (bindings) => {
          if (rule.guard && !rule.guard(bindings)) return false;
          matches.push({ id: rule.id, bindings });
          return true;
        });
      return { matches, complete: true, remaining };
    } catch (e) {
      if (!(e instanceof MatchLimit)) throw e;
      return { matches, complete: false, remaining };
    }
  };
}
