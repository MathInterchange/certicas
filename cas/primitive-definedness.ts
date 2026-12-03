import {
  format,
  plus,
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const undefinedAtPoint = Symbol("undefined");
type Evaluation = Rational | typeof undefinedAtPoint | undefined;

// An exact input value here also certifies local definedness in x: divisions
// have nonzero denominators and every exponent is a fixed integer at these
// parameter values. Unknown operations and ambiguous 0^0 remain undecided.
function evaluate(f: Formula, point: ReadonlyMap<string, bigint>): Evaluation {
  if (typeof f === "number")
    return Number.isSafeInteger(f) ? [BigInt(f), 1n] : undefined;
  if (typeof f === "string") {
    const n = point.get(f);
    return n === undefined ? undefined : [n, 1n];
  }
  if (!Array.isArray(f)) return;
  const [op, l, r] = f;
  if (
    !["Negate", "Add", "Subtract", "Divide", "Multiply", "Power"].includes(
      op,
    ) ||
    f.length !== (op === "Negate" ? 2 : 3)
  )
    return;
  const a = evaluate(l, point);
  if (a === undefinedAtPoint || a === undefined) return a;
  if (op === "Negate") return [-a[0], a[1]];
  const b = evaluate(r, point);
  if (b === undefinedAtPoint || b === undefined) return b;
  switch (op) {
    case "Add":
      return plus(a, b);
    case "Subtract":
      return plus(a, [-b[0], b[1]]);
    case "Multiply":
      return times(a, b);
    case "Divide":
      return b[0] === 0n ? undefinedAtPoint : times(a, rational(b[1], b[0]));
    case "Power": {
      if (
        JSON.stringify(r).includes('"x"') ||
        b[1] !== 1n ||
        b[0] > 32n ||
        b[0] < -32n
      )
        return;
      if (a[0] === 0n && b[0] <= 0n)
        return b[0] === 0n ? undefined : undefinedAtPoint;
      const [u, v] = b[0] < 0n ? [a[1], a[0]] : a;
      const e = b[0] < 0n ? -b[0] : b[0];
      if ((u.toString(2).length + v.toString(2).length) * Number(e) > 4096)
        return;
      return rational(u ** e, v ** e);
    }
  }
}

export function primitiveDomainCounterexample(
  input: Formula,
  candidate: Formula,
  parameters: readonly string[],
  positiveBase?: Formula,
): Verdict | undefined {
  const names = ["x", ...parameters];
  function* points() {
    const base = new Map(names.map((name) => [name, 1n]));
    yield base;
    // A vanished slope and an exponent of -1 are common exceptional cases.
    for (const n of [0n, -1n, 2n])
      for (const name of names) yield new Map(base).set(name, n);
  }
  for (const point of points()) {
    if (positiveBase !== undefined) {
      const b = evaluate(positiveBase, point);
      if (!Array.isArray(b) || b[0] <= 0n) continue;
    }
    const value = evaluate(input, point);
    if (
      !Array.isArray(value) ||
      evaluate(candidate, point) !== undefinedAtPoint
    )
      continue;
    return {
      status: "refuted",
      reason:
        "The integral request is locally defined at this exact assignment, but the proposed primitive is undefined there.",
      point: Object.fromEntries(
        [...point].map(([key, n]) => [
          key,
          { numerator: String(n), denominator: "1" },
        ]),
      ),
      artifact: {
        integrand: format(value as Rational),
        candidate: "undefined",
        parameters,
      },
    };
  }
}
