import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
  differentiateAxis,
} from "./polynomial-primitive.ts";
import {
  coefficients,
  degree,
  rationalFraction,
  poleSum,
  poleStudy,
  minusF as sub,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { pushCoordinate } from "./trig-substitution.ts";
const key = (x: F) => JSON.stringify(x);
function root(f: F): { arg: F; order: number } | undefined {
  if (typeof f !== "object") return;
  if (f[0] === "Sqrt" && f.length === 2) return { arg: f[1], order: 2 };
  if (
    f[0] === "Power" &&
    f.length === 3 &&
    typeof f[2] === "object" &&
    f[2][0] === "Divide" &&
    f[2][1] === 1 &&
    typeof f[2][2] === "number" &&
    [2, 3, 4, 5].includes(f[2][2])
  )
    return { arg: f[1], order: f[2][2] };
}
function hasX(f: F): boolean {
  return f === "x" || (typeof f === "object" && f.slice(1).some(hasX));
}
function outermost(f: F): F | undefined {
  if (!hasX(f) || typeof f !== "object") return;
  if (root(f)) return f;
  for (const c of f.slice(1)) {
    const s = outermost(c);
    if (s) return s;
  }
}
export function nestedRadical(input: F, parameters: readonly string[]) {
  const top = outermost(input);
  if (!top) return;
  const ring = new SparseRing(["x", ...parameters], "lex"),
    map = new Map<string, F>(),
    guards = new Map<string, F>();
  let current = top,
    t: F = "x";
  const changes: object[] = [];
  while (current !== "x") {
    const spec = root(current);
    if (!spec || changes.length >= 5) return;
    const next = outermost(spec.arg) ?? "x";
    function rename(f: F): F {
      if (key(f) === key(next)) return "x";
      if (f === "x") return "?";
      return typeof f === "object" ? [f[0], ...f.slice(1).map(rename)] : f;
    }
    const affine = expand(ring, rename(spec.arg));
    if (!affine || degree(affine) !== 1) return;
    const [a, b] = [0, 1].map((j) =>
      polynomialFormula(coefficientX(affine, j)),
    );
    if (a === undefined || b === undefined) return;
    guards.set(key(spec.arg), ["Greater", spec.arg, 0]);
    if (typeof b !== "number") guards.set(key(b), ["NotEqual", b, 0]);
    map.set(key(current), t);
    changes.push({ radical: current, offset: a, slope: b, order: spec.order });
    t = div(sub(pow(t, spec.order), a), b);
    current = next;
  }
  map.set(key("x"), t);
  function pull(f: F): F {
    const hit = map.get(key(f));
    return hit ?? (typeof f === "object" ? [f[0], ...f.slice(1).map(pull)] : f);
  }
  const holes = new Map<string, F>(),
    R = rationalFraction(pull(input), ring, holes),
    I = rationalFraction(t, ring, holes);
  if (!R || !I) return;
  const [n, d] = I,
    dx = differentiateAxis(n, 0)
      .mul(d)
      .sub(n.mul(differentiateAxis(d, 0)));
  const N = R[0].mul(dx),
    D = R[1].mul(d.pow(2));
  const [u, v] = [N, D].map(coefficients);
  if (!u || !v) return;
  for (const f of holes.values()) {
    const g = pushCoordinate(f, top);
    guards.set(key(g), g);
  }
  const primitive = degree(D) === 0 ? polynomialFormula(N, true) : undefined;
  const value =
    primitive !== undefined
      ? div(pushCoordinate(primitive, top), v[0])
      : poleSum(u, v, top);
  return poleStudy(
    value,
    [...guards.values()],
    "invert successive affine radicals",
    "Each positive root is inverted by raising the new coordinate to its exact order and solving an affine equation. The successive inverse maps give the stated source and Jacobian. Original denominator holes are retained.",
    { changes, inverse: t, numerator: u, denominator: v },
  );
}
