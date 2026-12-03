import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { chebyshevDifferential } from "./chebyshev-differential.ts";
import { parametricConic } from "./parametric-conic.ts";
import {
  rationalPolePrimitive,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
function* nodes(f: F): Generator<readonly [string, ...F[]]> {
  if (typeof f === "object") {
    yield f;
    for (const child of f.slice(1)) yield* nodes(child);
  }
}
export function principalComposition(input: F, parameters: readonly string[]) {
  const pair = [...nodes(input)].find(
    (f) =>
      f.length === 2 &&
      typeof f[1] === "object" &&
      f[1].length === 2 &&
      { Ln: "Exp", Arctanh: "Tanh", Arctan: "Tan" }[f[0]] === f[1][0],
  );
  if (!pair || typeof pair[1] !== "object") return;
  const u = pair[1][1],
    ring = new SparseRing(["x", ...parameters], "lex"),
    scalar = (f: F) => !hasX(f) && !!expand(ring, f);
  const guards: F[] = [],
    algebraicGuards: F[] = [];
  const h = pair[0],
    period: F = h === "Ln" ? "Pi" : div("Pi", 2);
  let replacement = u,
    integer: F = 0;
  if (h === "Arctan") {
    integer = ["Floor", add(div(["Re", u], "Pi"), div(1, 2))];
    replacement = sub(u, mul("Pi", integer));
    guards.push(["Less", ["Abs", ["Re", replacement]], period]);
  } else guards.push(["Less", ["Abs", ["Im", u]], period]);
  function replace(f: F): F {
    if (same(f, pair!)) return replacement;
    return typeof f !== "object" ? f : [f[0], ...f.slice(1).map(replace)];
  }
  const smaller = replace(input);
  let value: F | undefined, innerProof: unknown;
  function monomial(n: F): F {
    const k = add(1, n),
      power: F = ["Power", "x", k],
      log: F = ["Ln", "x"];
    if (typeof n === "number") return n === -1 ? log : div(power, k);
    return ["Which", ["Equal", n, -1], log, "True", div(power, k)];
  }
  if (h === "Arctan" && typeof input === "object" && input[0] === "Multiply") {
    const weight = same(input[1], pair)
      ? input[2]
      : same(input[2], pair)
        ? input[1]
        : undefined;
    const P = expand(ring, u);
    if (
      typeof weight === "object" &&
      weight[0] === "Power" &&
      weight[1] === "x" &&
      scalar(weight[2]) &&
      P &&
      P.terms.every(([v]) => v[0] <= 1)
    ) {
      const a = polynomialFormula(coefficientX(P, 0)),
        b = polynomialFormula(coefficientX(P, 1));
      if (a !== undefined && b !== undefined)
        value = add(
          mul(sub(a, mul("Pi", integer)), monomial(weight[2])),
          mul(b, monomial(add(1, weight[2]))),
        );
      guards.push(["Greater", ["Re", "x"], 0]);
    }
  }
  if (
    h === "Ln" &&
    same(input, pair) &&
    typeof u === "object" &&
    u[0] === "Add"
  ) {
    for (const [a, term] of [
      [u[1], u[2]],
      [u[2], u[1]],
    ]) {
      if (!scalar(a) || typeof term !== "object" || term[0] !== "Multiply")
        continue;
      for (const [b, z] of [
        [term[1], term[2]],
        [term[2], term[1]],
      ]) {
        if (
          !scalar(b) ||
          typeof z !== "object" ||
          z[0] !== "Power" ||
          z[1] !== "x" ||
          !scalar(z[2])
        )
          continue;
        value = add(mul(a, "x"), mul(b, monomial(z[2])));
        guards.push(["Greater", ["Re", "x"], 0]);
        break;
      }
    }
  }
  let complexVariable = true;
  if (value === undefined) {
    const inner =
      rationalPolePrimitive(smaller, parameters) ??
      parametricConic(smaller, parameters) ??
      chebyshevDifferential(smaller, parameters);
    if (!inner) return;
    const body = inner.value(),
      proof = inner.assess(body);
    if (proof.status !== "proven") return;
    complexVariable = false;
    for (const p of inner.premises)
      algebraicGuards.push(JSON.parse(p.expression.source.text));
    innerProof = proof.artifact;
    value = body;
  }
  const result = value,
    premises = [...guards, ...algebraicGuards].map((g, i) => ({
      id: "principal-composition-" + i,
      expression: mathExpression(g),
    }));
  return {
    method: "integrate on a principal inverse-function strip",
    complexVariable,
    premises,
    value: () => structuredClone(result),
    assess(v: F): Verdict {
      if (!same(v, result))
        return {
          status: "unchecked",
          open: ["principal_inverse_composition"],
          reason: "The submitted primitive differs on the specified strip.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "The principal logarithm inverts exp on |Im(u)|<π and atanh inverts tanh on |Im(u)|<π/2. For atan(tan u), subtraction of an integer multiple of π selects the principal strip. That integer is locally constant away from its interfaces. Integration of the resulting powers or the inner algebraic certificate gives the stated derivative.",
        artifact: {
          originalComposition: pair,
          replacement,
          stripIndex: integer,
          innerCertificate: innerProof ?? {},
        },
      };
    },
  };
}
