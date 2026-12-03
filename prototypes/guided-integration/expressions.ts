// A deliberately small real, smooth MathJSON fragment with exact integer literals.
export type Op =
  | "Add"
  | "Subtract"
  | "Multiply"
  | "Divide"
  | "Power"
  | "Negate"
  | "Sin"
  | "Cos"
  | "Exp"
  | "Arctan";
export type Expr = number | string | readonly [Op, ...Expr[]];
export type Variable = "x" | "t";
export type Coordinates = string | readonly string[];
export function declared(
  name: unknown,
  coordinates: Coordinates,
): name is string {
  return (
    typeof name === "string" &&
    (typeof coordinates === "string"
      ? name === coordinates
      : coordinates.includes(name))
  );
}
export class Unsupported extends Error {}

const arity: Record<Op, number> = {
  Add: 2,
  Subtract: 2,
  Multiply: 2,
  Divide: 2,
  Power: 2,
  Negate: 1,
  Sin: 1,
  Cos: 1,
  Exp: 1,
  Arctan: 1,
};

export function read(input: unknown, variable: Coordinates): Expr {
  let nodes = 0;
  function visit(v: unknown): Expr {
    if (++nodes > 256)
      throw new Unsupported("Expression exceeds the teaching fragment");
    if (declared(v, variable)) return v;
    if (v === "C") return "C";
    if (typeof v === "number" && Number.isSafeInteger(v)) return v;
    if (
      !Array.isArray(v) ||
      typeof v[0] !== "string" ||
      !Object.hasOwn(arity, v[0])
    )
      throw new Unsupported("Unsupported expression or free variable");
    const op = v[0] as Op;
    if (v.length !== arity[op] + 1)
      throw new Unsupported("Invalid arity for " + op);
    if (op === "Power" && !(Number.isInteger(v[2]) && v[2] >= 1 && v[2] <= 12))
      throw new Unsupported(
        "Power expects a positive integer exponent up to 12",
      );
    return Object.freeze([op, ...Array.from(v.slice(1), visit)] as const);
  }
  return visit(input);
}

export function subst(f: Expr, name: Variable, value: Expr): Expr {
  if (typeof f !== "object") return f === name ? value : f;
  const [op, ...args] = f;
  return [op, ...args.map((a) => subst(a, name, value))];
}

export function derivative(f: Expr, v: string): Expr {
  if (typeof f !== "object") return f === v ? 1 : 0;
  const [op, a, b] = f;
  const da = derivative(a, v);
  switch (op) {
    case "Add":
    case "Subtract":
      return [op, da, derivative(b, v)];
    case "Multiply":
      return ["Add", ["Multiply", da, b], ["Multiply", a, derivative(b, v)]];
    case "Divide":
      return [
        "Divide",
        ["Subtract", ["Multiply", da, b], ["Multiply", a, derivative(b, v)]],
        ["Power", b, 2],
      ];
    case "Power":
      return b === 1
        ? da
        : ["Multiply", b, ["Multiply", ["Power", a, Number(b) - 1], da]];
    case "Negate":
      return ["Negate", da];
    case "Sin":
      return ["Multiply", ["Cos", a], da];
    case "Cos":
      return ["Negate", ["Multiply", ["Sin", a], da]];
    case "Exp":
      return ["Multiply", f, da];
    case "Arctan":
      return ["Divide", da, ["Add", 1, ["Power", a, 2]]];
  }
}

// Conservative sign sets, checked on the original tree before any cancellation.
const negative = 1,
  zero = 2,
  positive = 4,
  any = 7;
export function signs(f: Expr): number {
  if (typeof f === "number") return f < 0 ? negative : f > 0 ? positive : zero;
  if (typeof f === "string") return any;
  const [op, a, b] = f,
    left = signs(a);
  if (op === "Exp") return positive;
  if (op === "Sin" || op === "Cos" || op === "Arctan") return any;
  const flip = (s: number) =>
    ((s & negative) << 2) | (s & zero) | ((s & positive) >> 2);
  if (op === "Negate") return flip(left);
  if (op === "Power")
    return Number(b) % 2
      ? left
      : (left & zero) | (left & (positive | negative) ? positive : 0);
  const right = signs(b);
  if (op === "Divide" && right & zero)
    throw new Unsupported(
      "Denominator must be nonzero on the entire declared domain",
    );
  let result = 0;
  for (const i of [-1, 0, 1])
    for (const j of [-1, 0, 1]) {
      if (!(left & (1 << (i + 1))) || !(right & (1 << (j + 1)))) continue;
      if (op === "Add" || op === "Subtract") {
        const k = op === "Add" ? j : -j;
        result |= i * k < 0 ? any : 1 << (Math.sign(i + k) + 1);
      } else result |= 1 << (i * j + 1);
    }
  return result;
}
