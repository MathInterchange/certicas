import {
  read,
  declared,
  type Expr,
  type Op,
  type Coordinates,
} from "./expressions.ts";

const functions = new Map<string, Op>([
  ["sin", "Sin"],
  ["cos", "Cos"],
  ["exp", "Exp"],
  ["atan", "Arctan"],
]);
export function parse(text: string, variable: Coordinates): Expr {
  if (text.length > 2000) throw Error("Expression too long");
  const tokens = text.match(/[A-Za-z][A-Za-z_0-9]*|\d+|[^\s]/g) ?? [];
  if (tokens.length > 256) throw Error("Too many tokens");
  let i = 0;
  function take(s: string) {
    if (tokens[i] !== s) return false;
    i++;
    return true;
  }
  function need(s: string) {
    if (!take(s)) throw Error("Expected " + s);
  }
  function primary(): Expr {
    if (take("(")) {
      const result = sum();
      need(")");
      return result;
    }
    const s = tokens[i++];
    if (!s) throw Error("Expected an expression");
    if (/^\d+$/.test(s)) return Number(s);
    const op = functions.get(s);
    if (op && tokens[i] === "(") {
      need("(");
      const a = sum();
      need(")");
      return [op, a];
    }
    if (declared(s, variable) || s === "C") return s;
    throw Error("Unknown token " + s);
  }
  function unary(): Expr {
    if (take("-")) return ["Negate", unary()];
    const a = primary();
    return take("^") ? ["Power", a, unary()] : a;
  }
  function product(): Expr {
    let a = unary();
    for (;;) {
      if (take("*")) a = ["Multiply", a, unary()];
      else if (take("/")) a = ["Divide", a, unary()];
      else return a;
    }
  }
  function sum(): Expr {
    let a = product();
    for (;;) {
      if (take("+")) a = ["Add", a, product()];
      else if (take("-")) a = ["Subtract", a, product()];
      else return a;
    }
  }
  const result = sum();
  if (i !== tokens.length) throw Error("Unexpected token " + tokens[i]);
  return read(result, variable);
}
export function print(f: Expr): string {
  if (typeof f !== "object") return String(f);
  const [op, a, b] = f;
  for (const [name, head] of functions)
    if (head === op) return name + "(" + print(a) + ")";
  if (op === "Negate") return "(-" + print(a) + ")";
  const sign = (
    {
      Add: "+",
      Subtract: "-",
      Multiply: "*",
      Divide: "/",
      Power: "^",
    } as Record<string, string>
  )[op];
  return "(" + print(a) + sign + print(b) + ")";
}
