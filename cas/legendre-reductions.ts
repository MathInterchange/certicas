import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { slopeOf } from "./affine-power.ts";
import { mathExpression } from "./mathjson.ts";
import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
const is = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const square = (a: F): F => ["Power", a, 2];
const times = (a: F, b: F): F => ["Multiply", a, b];
const over = (a: F, b: F): F => ["Divide", a, b];
const fixed = (f: F, params: readonly string[]): boolean =>
  typeof f === "number"
    ? Number.isSafeInteger(f)
    : typeof f === "string"
      ? params.includes(f)
      : [
          "Sqrt",
          "Negate",
          "Power",
          "Add",
          "Subtract",
          "Multiply",
          "Divide",
        ].includes(f[0]) &&
        f.length === (["Sqrt", "Negate"].includes(f[0]) ? 2 : 3) &&
        f.slice(1).every((t) => fixed(t, params));

function radicalShape(input: F, params: readonly string[]) {
  if (!is(input, "Divide", 2) || !is(input[2], "Multiply", 2)) return;
  function radicand(f: F) {
    if (
      !is(f, "Sqrt", 1) ||
      !is(f[1], "Add", 2) ||
      f[1][1] !== 1 ||
      !is(f[1][2], "Divide", 2)
    )
      return;
    const [, term, d] = f[1][2];
    if (
      !is(term, "Multiply", 2) ||
      !same(term[2], square("x")) ||
      !fixed(term[1], params) ||
      !fixed(d, params)
    )
      return;
    return { term, k: term[1], d };
  }
  const A = radicand(input[2][1]),
    B = radicand(input[2][2]);
  if (!A || !B || !same(A.term, B.term)) return;
  // Recognize a distributive rearrangement of d1 + k x², retaining
  // the exact radicals in d1 as constant atoms.
  const numerator = input[1];
  if (
    !is(A.d, "Subtract", 2) ||
    !is(numerator, "Subtract", 2) ||
    !is(numerator[1], "Add", 2) ||
    !same(numerator[2], A.d[2]) ||
    !same(numerator[1][1], A.d[1]) ||
    !same(numerator[1][2], A.term)
  )
    return;
  const q2: F = over(["Negate", A.k], B.d),
    q: F = ["Sqrt", q2],
    u = times(q, "x"),
    m = over(B.d, A.d);
  const guards: F[] = [
    ["Greater", q2, 0],
    ["Greater", m, 0],
    ["Less", m, 1],
    ["Less", ["Abs", u], 1],
    ["Element", A.d, "Reals"],
  ];
  return {
    value: times(over(A.d, q), ["EllipticE", ["Arcsin", u], m]),
    guards,
    derivative:
      "With u=q*x, q²=-k/d2 and m=d2/d1, E(asin(u)|m) differentiates to q sqrt(1-mu²)/sqrt(1-u²). Multiplication by d1/q recovers (d1+kx²) divided by the two original roots on the regular real chart.",
    obstruction:
      "For 0<m<1 the square-free curve y²=(1-u²)(1-mu²) is elliptic. The odd differential (1-mu²)du/y has only double poles at the two points at infinity and zero residues. By Liouville’s theorem a residue-free elementary Abelian differential is exact: group constants in logarithmic derivatives over Q, clear denominators, and each resulting function has zero divisor and hence is constant. An odd primitive on the curve would have the form y R(u), with at most simple poles at infinity and no finite poles. A finite pole of R survives even at a branch point, so R must be polynomial. Then y R has order at least two at infinity unless R=0. The nonzero differential contradicts exactness. Trace from any finite algebraic extension descends a primitive to this curve.",
    proofMethod: "Liouville criterion for a residue-free elliptic differential",
  };
}

function waveShape(input: F, params: readonly string[]) {
  if (
    !is(input, "Multiply", 2) ||
    !is(input[1], "Power", 2) ||
    input[1][2] !== 2 ||
    !is(input[1][1], "Sin", 1) ||
    !is(input[2], "Power", 2) ||
    !is(input[2][1], "Sin", 1) ||
    !same(input[2][2], over(7, 2))
  )
    return;
  const phase = input[1][1][1],
    twice = input[2][1][1],
    b = slopeOf(phase, params);
  if (!b) return;
  const K = new SparseRing(["x", ...params], "lex"),
    p = expand(K, phase),
    d = expand(K, twice);
  if (!p || !d?.equals(p.scale([2n, 1n]))) return;
  const s: F = ["Sin", twice],
    c: F = ["Cos", twice],
    phi: F = ["Subtract", phase, over("Pi", 4)];
  // I_n = -cos(v) sin(v)^(n-1)/n + ((n-1)/n) I_(n-2).
  let I: F = times(2, ["EllipticF", phi, 2]);
  for (const n of [3, 7])
    I = [
      "Subtract",
      times(over(n - 2, n), I),
      times(over(2, n), times(c, ["Power", s, over(n - 2, 2)])),
    ];
  return {
    value: over(
      ["Subtract", I, times(over(2, 9), ["Power", s, over(9, 2)])],
      times(4, b),
    ),
    guards: [
      ["NotEqual", b, 0],
      ["Less", ["Abs", phi], over(1, 2)],
    ] as F[],
    derivative:
      "For v=2(a+bx), sin²(v/2)=(1-cos(v))/2. Apply the sine-power recurrence twice, ending at I_-1/2 = 2F(v/2−π/4|2), since 1−2sin²(v/2−π/4)=sin(v)>0 on this chart. The remaining cosine-weighted term integrates to 2 sin(v)^(9/2)/9. The change of variable contributes 1/(4b).",
    obstruction:
      "Subtract the elementary cosine-weighted term. On a regular subinterval with sin(v)>0, substituting u=cos(v) reduces the remaining differential to a nonzero constant times (1-u²)^(5/4)du. For this binomial differential the Chebyshev integers test gives 5/4, 1/2 and 7/4, none integral. Its primitive is non-elementary.",
    proofMethod: "Chebyshev criterion for a binomial differential",
  };
}
export function legendreReduction(input: F, parameters: readonly string[]) {
  const shape = radicalShape(input, parameters) ?? waveShape(input, parameters);
  if (!shape) return;
  const premises = shape.guards.map((g, i) => ({
    id: "legendre-chart-" + i,
    expression: mathExpression(g),
  }));
  const used = premises.map((p) => p.id);
  return {
    method: "Legendre integral on a regular real chart",
    proofMethod: shape.proofMethod,
    premises,
    value: () => structuredClone(shape.value),
    assess: (candidate: F): Verdict =>
      same(candidate, shape.value)
        ? {
            status: "proven",
            used,
            reason: shape.derivative,
            artifact: { regularChart: shape.guards },
          }
        : {
            status: "unchecked",
            reason: "The submitted form differs from the verified reduction.",
            open: ["legendre_reduction"],
          },
    nonElementarity: (): Verdict => ({
      status: "proven",
      used,
      reason: shape.obstruction,
      artifact: { criterion: shape.proofMethod },
    }),
  };
}
