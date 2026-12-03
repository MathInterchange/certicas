import { gcd, inverse, mod } from "../prototypes/integer-factorization/math.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { expand } from "./polynomial-primitive.ts";
import { SparseRing } from "./sparse.ts";
import { translate } from "./normalize-mathjson.mjs";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const name = (v: unknown): v is string =>
  typeof v === "string" && /^[A-Za-z][A-Za-z0-9_]*$/.test(v);
function affine(f: Formula, vars: string[]) {
  const p = expand(new SparseRing(vars, "lex"), f);
  if (
    !p ||
    p.terms.some(([e, c]) => c[1] !== 1n || e.reduce((s, j) => s + j, 0) > 1)
  )
    return;
  return [
    p.terms.find(([e]) => e.every((k) => k === 0))?.[1][0] ?? 0n,
    ...vars.map((_, j) => p.terms.find(([e]) => e[j] === 1)?.[1][0] ?? 0n),
  ];
}
export function diophantineLine(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "parameter", "premises"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Solve", 2) || !node(cmd[2], "List", 2)) return;
  const eq = node(cmd[1], "List", 1) ? cmd[1][1] : cmd[1],
    [, u, v] = cmd[2],
    k = source.parameter ?? "k";
  if (
    !node(eq, "Equal", 2) ||
    !name(u) ||
    !name(v) ||
    !name(k) ||
    new Set([u, v, k]).size !== 3
  )
    return;
  const dom = source.domains;
  if (
    !dom ||
    typeof dom !== "object" ||
    Object.keys(dom).length !== 2 ||
    Reflect.get(dom, u) !== "integer" ||
    Reflect.get(dom, v) !== "integer"
  )
    return;
  const coeff = affine(["Subtract", eq[1], eq[2]], [u, v]);
  if (!coeff) return;
  const [c, a, b] = coeff,
    d = gcd(a, b);
  if (!d) return;
  const rhs = -c,
    empty = rhs % d !== 0n,
    du = b / d,
    dv = -a / d;
  const modulus = du < 0n ? -du : du;
  const u0 = empty
    ? 0n
    : !b
      ? rhs / a
      : modulus === 1n
        ? 0n
        : mod((rhs / d) * inverse(a / d, modulus), modulus);
  const v0 = empty || !b ? 0n : (rhs - a * u0) / b;
  const line = (start: bigint, step: bigint): Formula => [
    "Add",
    numberValue([start, 1n]),
    ["Multiply", numberValue([step, 1n]), k],
  ];
  const value: Formula = empty
    ? ["Set"]
    : [
        "ImageSet",
        ["Function", ["Tuple", line(u0, du), line(v0, dv)], k],
        "Integers",
      ];
  function assess(f: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted family leaves an integer solution or the primitive generator of the nullspace unverified.",
      open: ["complete_affine_integer_lattice"],
    };
    if (empty) {
      if (!node(f, "Set", 0)) return open;
      return {
        status: "proven",
        reason:
          "The gcd of the integer coefficients does not divide the right-hand side, so the solution set is empty.",
        artifact: { gcd: String(d), rhs: String(rhs) },
      };
    }
    if (
      !node(f, "ImageSet", 2) ||
      f[2] !== "Integers" ||
      !node(f[1], "Function", 2) ||
      !node(f[1][1], "Tuple", 2) ||
      !name(f[1][2])
    )
      return open;
    const param = f[1][2],
      U = affine(f[1][1][1], [param]),
      V = affine(f[1][1][2], [param]);
    if (
      !U ||
      !V ||
      a * U[0] + b * V[0] !== rhs ||
      a * U[1] + b * V[1] !== 0n ||
      gcd(U[1], V[1]) !== 1n
    )
      return open;
    return {
      status: "proven",
      reason:
        "The submitted integer base point satisfies the equation. Its displacement is orthogonal to the coefficient row and its entries have gcd one. It generates the entire rank-one integer kernel in either orientation, so the parameter covers precisely all solutions.",
      artifact: {
        gcd: String(d),
        base: [String(U[0]), String(V[0])],
        generator: [String(U[1]), String(V[1])],
        parameterDomain: "Z",
      },
    };
  }
  return { value, assess };
}
