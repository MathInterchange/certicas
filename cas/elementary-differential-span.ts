// Look for a rational linear combination whose derivative is the requested
// differential. Coordinates are exponential/log atoms and one algebraic root.
import { SparseRing, SparsePolynomial as Poly } from "./sparse.ts";
import {
  rationalFraction,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { polynomialFormula } from "./polynomial-primitive.ts";
import {
  rational,
  times,
  plus,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { numberValue, type Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const key = (f: F) => JSON.stringify(f);
const node = (f: F, h: string): f is readonly [string, ...F[]] =>
  typeof f === "object" && f[0] === h;
function rootOrder(f: F) {
  if (!node(f, "Power") || !node(f[2], "Divide")) return;
  const [_, a, b] = f[2];
  if (
    typeof a === "number" &&
    typeof b === "number" &&
    Number.isInteger(a) &&
    Number.isInteger(b) &&
    a >= 1 &&
    a < b &&
    b <= 6
  )
    return [a, b] as const;
}
function derivative(f: F): F {
  if (typeof f !== "object") return f === "x" ? 1 : 0;
  const [op, u, v] = f,
    du = derivative(u);
  if (op === "Ln") return div(du, u);
  if (op === "Exp") return mul(f, du);
  if (op === "Negate") return mul(-1, du);
  if (op === "Power") return div(mul(v, mul(f, du)), u);
  const dv = derivative(v);
  if (op === "Add") return add(du, dv);
  if (op === "Subtract") return sub(du, dv);
  if (op === "Multiply") return add(mul(du, v), mul(u, dv));
  if (op === "Divide") return div(sub(mul(du, v), mul(u, dv)), ["Power", v, 2]);
  throw new RangeError("outside the elementary differential field");
}
export function elementaryDifferentialSpan(
  input: F,
  parameters: readonly string[],
) {
  if (parameters.length || !node(input, "Divide")) return;
  const atoms = new Map<string, F>(),
    names = new Map<string, string>();
  let radical: { base: F; degree: number; name: string } | undefined,
    hasExp = false;
  function atom(f: F) {
    const k = key(f);
    let name = names.get(k);
    if (name === undefined) {
      name = "generator" + atoms.size;
      atoms.set(name, f);
      names.set(k, name);
    }
    return name;
  }
  function encode(f: F): F {
    if (typeof f !== "object") {
      if (typeof f !== "number" && f !== "x")
        throw new RangeError("unbound atom");
      return f;
    }
    const [op, u, v] = f;
    if (f.length !== (["Ln", "Exp", "Negate"].includes(op) ? 2 : 3))
      throw new RangeError("invalid operator arity");
    if (op === "Exp" || op === "Ln") {
      encode(u);
      hasExp ||= op === "Exp";
      return atom(f);
    }
    const root = rootOrder(f);
    if (root) {
      encode(u);
      if (!radical)
        radical = {
          base: u,
          degree: root[1],
          name: atom(["Power", u, ["Divide", 1, root[1]]]),
        };
      if (radical.degree !== root[1] || key(radical.base) !== key(u))
        throw new RangeError("multiple radicals");
      return root[0] === 1 ? radical.name : ["Power", radical.name, root[0]];
    }
    if (
      !["Add", "Subtract", "Multiply", "Divide", "Power", "Negate"].includes(
        op,
      ) ||
      (op === "Power" &&
        !(typeof v === "number" && Number.isInteger(v) && Math.abs(v) <= 32))
    )
      throw new RangeError("unsupported generator");
    return [op, ...f.slice(1).map(encode)];
  }
  const encoded = encode(input);
  if (!hasExp || atoms.size > 5) return;
  const ring = new SparseRing(["x", ...atoms.keys()], "lex");
  const read = (f: F) => rationalFraction(f, ring, new Map());
  const src = read(encoded);
  if (!src) return;
  const algebraic = radical && read(encode(radical.base));
  if (radical && (!algebraic || !algebraic[1].equals(ring.constant(1)))) return;
  function reduce(p: Poly) {
    if (!radical || !algebraic) return p;
    const axis = ring.variables.indexOf(radical.name),
      q = radical.degree;
    let sum = ring.constant(0);
    for (const [e, c] of p.terms) {
      const n = e[axis],
        exponents = e.map((v, i) => (i === axis ? v % q : v));
      sum = sum.add(
        new Poly(ring, [[exponents, c]]).mul(
          algebraic[0].pow(Math.floor(n / q)),
        ),
      );
    }
    return sum;
  }
  function derivativeColumn(f: F) {
    const d = read(encode(derivative(f)));
    if (!d) return;
    const denominator = reduce(d[1]);
    if (!denominator.terms.length) return;
    return reduce(d[0].mul(src![1])).quotient(denominator);
  }
  function restore(f: F): F {
    return typeof f === "string"
      ? (atoms.get(f) ?? f)
      : typeof f === "object"
        ? [f[0], ...f.slice(1).map(restore)]
        : f;
  }
  const basis: F[] = [["Ln", "x"], "x"];
  for (const [name, f] of atoms) {
    if (node(f, "Exp")) basis.push(f, mul("x", f));
    // An expanded square (A+B exp(u))² in the input denominator supplies
    // a simple pole to the primitive. Read its shift from the coefficients.
    if (!node(f, "Exp")) continue;
    const axis = ring.variables.indexOf(name);
    const coefficients = [0, 1, 2].map(
      (n) =>
        new Poly(
          ring,
          src[1].terms
            .filter(([e]) => e[axis] === n)
            .map(([v, c]) => [v.map((d, i) => (i === axis ? 0 : d)), c]),
        ),
    );
    const [c0, c1, c2] = coefficients;
    if (c2.terms.length && src[1].terms.every(([v]) => v[axis] <= 2)) {
      const shift = c1.quotient(c2.scale([2n, 1n]));
      if (shift && shift.pow(2).mul(c2).equals(c0)) {
        const z = polynomialFormula(shift);
        if (z !== undefined) {
          const pole = add(f, restore(z));
          basis.push(div(1, pole), div("x", pole));
        }
      }
    }
  }
  if (radical)
    for (let k = 1; k < radical.degree; k++) {
      const z: F = ["Power", radical.base, ["Divide", k, radical.degree]];
      basis.push(z, mul("x", z));
    }
  type Row = { p: Poly; weights: Rational[] };
  const pivots = new Map<string, Row>();
  function cancel(p: Poly, weights: Rational[]): Row {
    while (p.terms.length) {
      const [e, c] = p.terms[0],
        r = pivots.get(e.join(","));
      if (!r) break;
      const a = r.p.terms[0][1],
        q = times(c, rational(-a[1], a[0]));
      p = p.add(r.p.scale(q));
      weights = weights.map((w, j) => plus(w, times(q, r.weights[j])));
    }
    return { p, weights };
  }
  for (const [i, f] of basis.entries()) {
    const p = derivativeColumn(f);
    if (!p) continue;
    const row = cancel(
      p,
      basis.map((_, j) => (j === i ? [1n, 1n] : zero)),
    );
    if (row.p.terms.length) pivots.set(row.p.terms[0][0].join(","), row);
  }
  const answer = cancel(
    reduce(src[0]),
    basis.map(() => zero),
  );
  if (answer.p.terms.length) return;
  const value = basis.reduce<F>(
    (s, f, i) =>
      add(
        s,
        mul(numberValue([-answer.weights[i][0], answer.weights[i][1]]), f),
      ),
    0,
  );
  const guards = new Map<string, F>();
  function domain(f: F) {
    if (typeof f !== "object") return;
    const [op, u, v] = f;
    const require = (g: F) => guards.set(key(g), g);
    if (op === "Ln" || rootOrder(f)) require(["Greater", ["Re", u], 0]);
    if (op === "Divide" && typeof v !== "number") require(["NotEqual", v, 0]);
    if (op === "Power" && typeof v === "number" && v < 0)
      require(["NotEqual", u, 0]);
    f.slice(1).forEach(domain);
  }
  domain(input);
  domain(value);
  const premises = [...guards.values()].map((g, i) => ({
    id: "differential-domain-" + i,
    expression: mathExpression(g),
  }));
  const check = derivativeColumn(value);
  if (!check?.equals(reduce(src[0]))) return;
  return {
    method:
      "recognize an elementary differential by exact coefficient elimination",
    complexVariable: true,
    premises,
    value: () => structuredClone(value),
    assess(v: F): Verdict {
      return key(v) === key(value)
        ? {
            status: "proven",
            used: premises.map((p) => p.id),
            reason:
              "Differentiation of the submitted linear combination, denominator clearing and reduction by the defining radical equation give the numerator of the original request coefficient by coefficient. The cut and divisor premises retain the domain of both literal expressions.",
            artifact: {
              generators: [...atoms.values()],
              coefficients: answer.weights.map((q) =>
                numberValue([-q[0], q[1]]),
              ),
            },
          }
        : {
            status: "unchecked",
            open: ["exact_differential_identity"],
            reason:
              "The submitted expression differs from the checked combination.",
          };
    },
  };
}
