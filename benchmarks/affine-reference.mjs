// Restricted, lossless functional spelling of the submitted MathJSON.
// The Julia evaluator interprets the same heads without evaluating Julia code.
export function printAffineReference(f, parameters = []) {
  if (!Array.isArray(f) || f[0] !== "Which") return;
  const names = new Set(["x", ...parameters]);
  let nodes = 0,
    hasSum = false;
  function print(v, bound, depth) {
    if (++nodes > 32768 || depth > 160) return;
    if (Number.isSafeInteger(v)) return String(v);
    if (typeof v === "string") {
      if (v === "ImaginaryUnit") return v;
      if (/^[A-Za-z][A-Za-z0-9_]*$/.test(v) && (names.has(v) || bound.has(v)))
        return v;
      return;
    }
    if (!Array.isArray(v)) return;
    const [op, ...args] = v;
    if (op === "Which" && args.length === 4 && args[2] === "True") {
      const [guard, yes, no] = [args[0], args[1], args[3]].map((a) =>
        print(a, bound, depth + 1),
      );
      if ([guard, yes, no].includes(undefined)) return;
      return `Which(${guard},${yes},True,${no})`;
    }
    if (op === "Element" && args.length === 2 && args[1] === "Integers") {
      const arg = print(args[0], bound, depth + 1);
      return arg === undefined ? undefined : `Element(${arg},Integers)`;
    }
    if (op === "Sum" && args.length === 2) {
      const limits = args[1];
      if (
        !Array.isArray(limits) ||
        limits.length !== 4 ||
        limits[0] !== "Limits"
      )
        return;
      const [, j, lo, hi] = limits;
      if (
        typeof j !== "string" ||
        !/^[A-Za-z][A-Za-z0-9_]*$/.test(j) ||
        names.has(j) ||
        bound.has(j)
      )
        return;
      const lower = print(lo, bound, depth + 1),
        upper = hi === "PositiveInfinity" ? hi : print(hi, bound, depth + 1);
      const body = print(args[0], new Set([...bound, j]), depth + 1);
      if ([lower, upper, body].includes(undefined)) return;
      hasSum = true;
      return `Sum(${body},Limits(${j},${lower},${upper}))`;
    }
    const arity = {
      Add: 2,
      Subtract: 2,
      Multiply: 2,
      Divide: 2,
      Power: 2,
      Equal: 2,
      GreaterEqual: 2,
      Binomial: 2,
      Hypergeometric1F1: 3,
      Hypergeometric2F1: 4,
      Re: 1,
      Factorial: 1,
      ExpIntegralEi: 1,
      Exp: 1,
      Negate: 1,
      Abs: 1,
      Ln: 1,
      Tanh: 1,
      Coth: 1,
      Tan: 1,
      Cot: 1,
      Sin: 1,
      Cos: 1,
      Sinh: 1,
      Cosh: 1,
      Arcsin: 1,
      Arccos: 1,
      Arcsinh: 1,
      Arccosh: 1,
      Sqrt: 1,
      Integrate: 2,
    };
    if (
      !Object.hasOwn(arity, op) ||
      args.length !== arity[op] ||
      (op === "Integrate" && args[1] !== "x")
    )
      return;
    const printed = args.map((a) => print(a, bound, depth + 1));
    if (printed.includes(undefined)) return;
    return op + "(" + printed.join(",") + ")";
  }
  const text = print(f, new Set(), 0);
  if (text && hasSum && text.length <= 262144) return text;
}
