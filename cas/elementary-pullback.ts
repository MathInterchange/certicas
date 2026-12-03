// Rationalizing coordinates for a positive root or an exponential of a principal inverse function.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  coefficientX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { inverseRationalParts } from "./inverse-rational-parts.ts";
import { parametricConic } from "./parametric-conic.ts";
import { nestedRadical } from "./nested-radical.ts";
import {
  rationalPolePrimitive,
  poleStudy,
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
const positive = (v: F): F => ["Greater", v, 0];
type Axis = {
  at: F;
  inverse: F;
  jacobian: F;
  guards: F[];
  rewrite: (f: F) => F | undefined;
};
const z: F = "x",
  square = pow(z, 2);
const reciprocalInverse = [
  "Arctanh",
  "Arccoth",
  "Arcsech",
  "Arccsch",
  "Arcsinh",
  "Arccosh",
];
function* nodes(f: F): Generator<readonly [string, ...F[]]> {
  if (typeof f === "object") {
    yield f;
    for (const child of f.slice(1)) yield* nodes(child);
  }
}

// The principal logarithm can jump here, but the jump disappears after exponentiation.
function evenInverseExponential(input: F, parameters: readonly string[]) {
  const identities: { original: F; rational: F }[] = [];
  const guards: F[] = [];
  function rewrite(f: F): F {
    if (typeof f !== "object") return f;
    const t = f[1];
    if (
      f[0] === "Exp" &&
      f.length === 2 &&
      typeof t === "object" &&
      t[0] === "Multiply" &&
      t.length === 3
    ) {
      const k = t[1],
        h = t[2];
      if (
        typeof k === "number" &&
        Number.isSafeInteger(k) &&
        k !== 0 &&
        k % 2 === 0 &&
        typeof h === "object" &&
        h.length === 2 &&
        (h[0] === "Arccoth" || h[0] === "Arctanh")
      ) {
        const u = h[1];
        guards.push(["NotEqual", u, 1], ["NotEqual", u, -1]);
        if (h[0] === "Arccoth") guards.push(["NotEqual", u, 0]);
        const ratio = div(
          add(1, u),
          h[0] === "Arccoth" ? sub(u, 1) : sub(1, u),
        );
        const rational = pow(ratio, k / 2);
        identities.push({ original: f, rational });
        return rational;
      }
    }
    return [f[0], ...f.slice(1).map(rewrite)];
  }
  const transformed = rewrite(input);
  if (!identities.length) return;
  const inner = rationalPolePrimitive(transformed, parameters);
  if (!inner) return;
  const value = inner.value(),
    proof = inner.assess(value);
  if (proof.status !== "proven") return;
  for (const p of inner.premises)
    guards.push(JSON.parse(p.expression.source.text));
  return poleStudy(
    value,
    [...new Map(guards.map((g) => [JSON.stringify(g), g])).values()],
    "reduce an even multiple of an inverse hyperbolic phase to a rational function",
    "On the real parameter axis the principal complex inverse is defined away from its recorded singularities. Exponentiating twice its logarithmic expression gives the displayed rational quotient on each side of the cut. Its integer powers therefore have the same rational value throughout every allowed component. The exact rational primitive is checked on each such interval.",
    {
      identities,
      rationalInput: transformed,
      rationalCertificate: proof.artifact ?? {},
    },
  );
}

export function elementaryPullback(input: F, parameters: readonly string[]) {
  if (JSON.stringify(input).includes('"Exp"')) {
    const rational = evenInverseExponential(input, parameters);
    if (rational) return rational;
  }
  const ring = new SparseRing(["x", ...parameters], "lex");
  function* axes(): Generator<Axis> {
    for (const node of nodes(input)) {
      let inv: F = node;
      if (node[0] === "Exp" && node.length === 2) {
        inv = node[1];
        if (
          typeof inv === "object" &&
          inv[0] === "Multiply" &&
          typeof inv[1] === "number" &&
          Number.isSafeInteger(inv[1])
        )
          inv = inv[2];
      } else if (
        !(node[0] === "Sqrt" && node.length === 2) &&
        !(node[0] === "Power" && same(node[2], ["Divide", 1, 2]))
      )
        continue;
      if (typeof inv !== "object" || !hasX(inv[1])) continue;
      const isRoot = node[0] !== "Exp";
      if (!isRoot && (!reciprocalInverse.includes(inv[0]) || inv.length !== 2))
        continue;
      const u = inv[1],
        poly = expand(ring, u);
      if (!poly || poly.terms.some(([v]) => v[0] > 1)) continue;
      const a = polynomialFormula(coefficientX(poly, 0)),
        b = polynomialFormula(coefficientX(poly, 1));
      if (a === undefined || b === undefined || b === 0) continue;
      const guards: F[] = typeof b === "number" ? [] : [["NotEqual", b, 0]];
      let U: F, J: F, at: F;
      if (isRoot) {
        U = square;
        J = mul(2, z);
        at = ["Sqrt", u];
        guards.push(positive(u));
      } else {
        at = ["Exp", inv];
        const sum = add(square, 1),
          diff = sub(square, 1),
          twice = mul(2, z);
        switch (inv[0]) {
          case "Arctanh":
            U = div(diff, sum);
            J = div(mul(4, z), pow(sum, 2));
            guards.push(positive(sub(1, pow(u, 2))));
            break;
          case "Arccoth":
            U = div(sum, diff);
            J = div(mul(-4, z), pow(diff, 2));
            guards.push(positive(sub(pow(u, 2), 1)));
            break;
          case "Arcsech":
            U = div(twice, sum);
            J = div(mul(-2, diff), pow(sum, 2));
            guards.push(positive(u), positive(sub(1, u)));
            break;
          case "Arccsch":
            U = div(twice, diff);
            J = div(mul(-2, sum), pow(diff, 2));
            guards.push(["NotEqual", u, 0]);
            break;
          case "Arcsinh":
            U = div(diff, twice);
            J = div(sum, mul(2, square));
            break;
          default:
            U = div(sum, twice);
            J = div(diff, mul(2, square));
            guards.push(positive(sub(u, 1)));
            break;
        }
      }
      yield {
        at,
        inverse: div(sub(U, a), b),
        jacobian: div(J, b),
        guards,
        rewrite(f: F) {
          if (isRoot) return same(f, node) ? z : undefined;
          if (typeof f === "object" && f[0] === "Exp" && f.length === 2) {
            if (same(f[1], inv)) return z;
            if (
              typeof f[1] === "object" &&
              f[1][0] === "Multiply" &&
              typeof f[1][1] === "number" &&
              Number.isSafeInteger(f[1][1]) &&
              same(f[1][2], inv)
            )
              return pow(z, f[1][1]);
          }
        },
      };
    }
  }
  for (const axis of axes()) {
    function transform(f: F): F {
      const changed = axis.rewrite(f);
      if (changed !== undefined) return changed;
      if (f === "x") return axis.inverse;
      return typeof f !== "object" ? f : [f[0], ...f.slice(1).map(transform)];
    }
    const differential = mul(transform(input), axis.jacobian);
    const inner =
      inverseRationalParts(differential, parameters) ??
      rationalPolePrimitive(differential, parameters) ??
      parametricConic(differential, parameters) ??
      nestedRadical(differential, parameters);
    if (!inner) continue;
    const body = inner.value(),
      proof = inner.assess(body);
    if (proof.status !== "proven") continue;
    function compose(f: F): F {
      if (f === "x") return axis.at;
      if (
        typeof f !== "object" ||
        (f[0] === "Function" && f.slice(2).includes("x"))
      )
        return f;
      return [f[0], ...f.slice(1).map(compose)];
    }
    const value = compose(body);
    const guards = [
      ...axis.guards,
      ...inner.premises.map((p) =>
        compose(JSON.parse(p.expression.source.text)),
      ),
    ];
    const premises = [
      ...new Map(guards.map((g) => [JSON.stringify(g), g])).values(),
    ].map((g, i) => ({
      id: "pullback-domain-" + i,
      expression: mathExpression(g),
    }));
    return {
      method: "integrate in a rationalizing root or exponential coordinate",
      premises,
      value: () => structuredClone(value),
      assess(f: F): Verdict {
        if (!same(f, value))
          return {
            status: "unchecked",
            open: ["rational_coordinate_pullback"],
            reason:
              "The submitted composition differs from the checked coordinate primitive.",
          };
        return {
          status: "proven",
          used: premises.map((p) => p.id),
          reason:
            "On the declared real interval the principal coordinate inverts the displayed rational map. Substituting it and the exact Jacobian gives the differential checked by the inner certificate. The chain rule cancels the Jacobian on the preimage of its regular domain.",
          artifact: {
            coordinate: axis.at,
            inverse: axis.inverse,
            jacobian: axis.jacobian,
            differential,
            innerCertificate: proof.artifact ?? {},
          },
        };
      },
    };
  }
}
