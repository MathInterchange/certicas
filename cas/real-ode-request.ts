import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import type { Formula } from "./logarithmic.ts";
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;

// The duplicate command, domains and data are part of the checked request.
export function realOdeRequest(
  source: Record<string, unknown>,
  initialPair = false,
) {
  if (!source || !node(source.command, "DSolve", 3)) return;
  const [, equations, y, x] = source.command;
  if (
    typeof x !== "string" ||
    typeof y !== "string" ||
    x === y ||
    ![x, y].every((s) => /^[a-z][a-z0-9]*$/.test(s)) ||
    !(node(equations, "List", 1) || (initialPair && node(equations, "List", 3)))
  )
    return;
  const eq = equations[1],
    initial = equations.slice(2);
  const declared = source.domains;
  const names = new Set([x]);
  for (const datum of initial)
    if (node(datum, "Equal", 2) && typeof datum[2] === "string")
      names.add(datum[2]);
  if (
    !node(eq, "Equal", 2) ||
    Object.keys(source).some(
      (k) =>
        !["command", "equation", "initial", "domains", "premises"].includes(k),
    ) ||
    (source.equation !== undefined && !same(source.equation, eq)) ||
    (source.initial !== undefined && !same(source.initial, initial)) ||
    (source.premises !== undefined && !same(source.premises, [])) ||
    (declared !== undefined &&
      (!declared ||
        typeof declared !== "object" ||
        Array.isArray(declared) ||
        Object.entries(declared).some(
          ([name, domain]) => !names.has(name) || domain !== "real",
        )))
  )
    return;
  return { x, y, eq, initial };
}

export function secondOrderPolynomial({
  x,
  y,
  eq,
}: NonNullable<ReturnType<typeof realOdeRequest>>) {
  const yx = [y, x],
    dy = ["D", yx, x];
  const jets = new SparseRing([x, "Y", "DY", "DDY"], "lex");
  const atoms = new Map([
    [JSON.stringify(x), x],
    [JSON.stringify(yx), "Y"],
    [JSON.stringify(dy), "DY"],
    [JSON.stringify(["D", dy, x]), "DDY"],
  ]);
  return expand(
    jets,
    renameAtoms(translate(["Subtract", eq[1], eq[2]]), atoms),
  );
}
