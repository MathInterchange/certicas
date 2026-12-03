import { type Formula as F } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import { SparseRing } from "./sparse.ts";
import {
  expand,
  renameAtoms,
  polynomialFormula,
  coefficientX,
} from "./polynomial-primitive.ts";
import {
  plusF as add,
  timesF as mul,
  powerF as pow,
  overF as div,
  poleSum,
  poleStudy,
} from "./laurent-poles.ts";
import type { Verdict } from "./trace.ts";

const is = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const key = (f: F) => JSON.stringify(f);
const flat = (f: F): F[] =>
  is(f, "Multiply", 2) ? [...flat(f[1]), ...flat(f[2])] : [f];
export function certificate(
  value: F,
  guards: F[],
  method: string,
  reason: string,
  artifact: object,
) {
  const premises = guards.map((g, i) => ({
    id: "chain-domain-" + i,
    expression: mathExpression(g),
  }));
  return {
    method,
    premises,
    value: () => structuredClone(value),
    assess: (p: F): Verdict =>
      key(p) === key(value)
        ? {
            status: "proven",
            used: premises.map((p) => p.id),
            reason,
            artifact,
          }
        : {
            status: "unchecked",
            reason:
              "The submitted expression differs from the checked substitution.",
            open: ["chain_rule_identity"],
          },
  };
}

export function logarithmicProductDerivative(
  input: F,
  params: readonly string[],
) {
  const factors = flat(input);
  if (factors.length !== 4 || !is(input, "Multiply", 2)) return;
  const ex = factors.find(
    (f) =>
      is(f, "Power", 2) &&
      typeof f[1] === "string" &&
      params.includes(f[1]) &&
      key(f[2]).includes('"x"'),
  );
  const lg = factors.find((f) => is(f, "Power", 2) && is(f[1], "Ln", 1));
  const xpow = factors.find(
    (f) => is(f, "Power", 2) && f[1] === "x" && typeof f[2] === "number",
  );
  if (
    !ex ||
    !lg ||
    !xpow ||
    typeof ex !== "object" ||
    typeof lg !== "object" ||
    typeof xpow !== "object" ||
    !is(lg[1], "Ln", 1)
  )
    return;
  const [base, phase] = ex.slice(1),
    L = lg[1],
    n = lg[2],
    k = xpow[2];
  if (
    typeof k !== "number" ||
    !Number.isSafeInteger(k) ||
    k < 1 ||
    k > 32 ||
    typeof n !== "string" ||
    !params.includes(n)
  )
    return;
  if (
    !is(L[1], "Multiply", 2) ||
    !L[1].slice(1).includes("x") ||
    !L[1].slice(1).some((q) => typeof q === "string" && params.includes(q))
  )
    return;
  const ring = new SparseRing(["x", ...params], "lex"),
    p = expand(ring, phase);
  if (!p || p.terms.some(([v]) => v[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(p, 1));
  if (slope === undefined) return;
  const rem = factors.find((f) => f !== ex && f !== lg && f !== xpow);
  if (!rem) return;
  const slots = ["chainLogX", "chainLogBase"];
  if (slots.some((v) => params.includes(v))) return;
  const algebra = new SparseRing(["x", ...params, ...slots], "lex"),
    names = new Map<string, F>(algebra.variables.map((s) => [key(s), s]));
  names.set(key(L), slots[0]);
  names.set(key(["Ln", base]), slots[1]);
  const R = expand(algebra, renameAtoms(rem, names));
  if (!R) return;
  const factor = add(
    add(1, n),
    mul(L, add(k + 1, mul("x", mul(slope, ["Ln", base])))),
  );
  const P = expand(algebra, renameAtoms(factor, names)),
    scale = P && R.quotient(P);
  if (!scale || scale.terms.some(([v]) => v[0] || v.at(-1) || v.at(-2))) return;
  const c = polynomialFormula(scale);
  if (c === undefined) return;
  const value = mul(c, mul(ex, mul(pow("x", k + 1), ["Power", L, add(n, 1)])));
  return certificate(
    value,
    [
      ["Greater", base, 0],
      ["Greater", L[1], 1],
    ],
    "recognize an exact exponential and logarithmic product derivative",
    "The logarithmic argument is a nonzero constant times x, so its logarithm has derivative 1/x. Exact polynomial division matches the three product-rule terms, including the affine phase slope. The positive logarithm permits arbitrary real powers.",
    { degree: k, phaseSlope: slope, constant: c },
  );
}

export function formalChain(input: F, params: readonly string[]) {
  if (
    !is(input, "Divide", 2) ||
    !is(input[2], "Add", 2) ||
    !key(input).includes('"FormalDerivativeAt"')
  )
    return;
  const [, a, term] = input[2],
    terms = flat(term),
    b = terms.find((t) => typeof t === "string" && params.includes(t));
  if (
    typeof a !== "string" ||
    !params.includes(a) ||
    !b ||
    terms.filter((t) => t === b).length !== 1
  )
    return;
  const powers = terms.filter((t) => t !== b);
  if (!powers.length || powers.length > 4) return;
  const guards: F[] = [
    ["Greater", a, 0],
    ["Greater", b, 0],
  ];
  const atoms = new Map<string, F>(),
    variables: string[] = [];
  let h: F = 1,
    dh: F = 0;
  for (const p of powers) {
    if (
      !is(p, "Power", 2) ||
      typeof p[2] !== "number" ||
      p[2] % 2 ||
      p[2] < 2 ||
      p[2] > 24
    )
      return;
    const v = p[1],
      j = p[2] / 2,
      formal = is(v, "FormalDerivativeAt", 2);
    const fn = formal ? v[2] : v,
      m = formal ? v[1] : 0;
    if (
      typeof fn !== "object" ||
      fn.length !== 2 ||
      fn[1] !== "x" ||
      !["f", "g"].includes(fn[0])
    )
      return;
    if (typeof m === "string" && params.includes(m))
      guards.push(["Element", m, "Integers"], ["GreaterEqual", m, 0]);
    else if (typeof m !== "number" || !Number.isSafeInteger(m) || m < 0) return;
    const next = typeof m === "number" ? m + 1 : add(1, m),
      dv: F = ["FormalDerivativeAt", next, fn];
    guards.push(["RealDifferentiableThroughOrder", fn, "x", next]);
    for (const t of [v, dv])
      if (!atoms.has(key(t))) {
        const s = "jet" + atoms.size;
        atoms.set(key(t), s);
        variables.push(s);
      }
    dh = add(mul(dh, pow(v, j)), mul(h, mul(j, mul(pow(v, j - 1), dv))));
    h = mul(h, pow(v, j));
  }
  const ring = new SparseRing(variables, "lex"),
    num = expand(ring, renameAtoms(input[1], atoms)),
    derived = expand(ring, renameAtoms(dh, atoms));
  if (!derived || !num?.equals(derived)) return;
  const scale: F = ["Sqrt", div(b, a)];
  return certificate(
    div(["Arctan", mul(scale, h)], mul(a, scale)),
    guards,
    "pull back an arctangent by a product of formal jets",
    "The jet premise identifies the derivative of each jet with the next jet on the interval. Exact expansion verifies the numerator is h′ and the denominator is a+b h². The real arctangent derivative gives h′/(a+b h²) on the declared chart.",
    { coordinate: h, jetDerivative: dh },
  );
}

export function doubleAngleRadical(input: F, params: readonly string[]) {
  if (
    !is(input, "Multiply", 2) ||
    !is(input[1], "Power", 2) ||
    !is(input[1][1], "Sin", 1) ||
    !is(input[2], "Power", 2) ||
    !is(input[2][1], "Sin", 1) ||
    key(input[2][2]) !== key(div(1, 2))
  )
    return;
  const n = input[1][2],
    phase = input[1][1][1],
    twice = input[2][1][1];
  if (typeof n !== "number" || n < 1 || n > 11 || n % 2 !== 1) return;
  const ring = new SparseRing(["x", ...params], "lex"),
    p = expand(ring, phase),
    q = expand(ring, twice);
  if (!p || !q?.equals(p.scale([2n, 1n])) || p.terms.some(([v]) => v[0] > 1))
    return;
  const b = polynomialFormula(coefficientX(p, 1));
  if (b === undefined || b === 0) return;
  const coordinate: F = ["Sqrt", ["Tan", phase]],
    T = ring.generator("x"),
    power = (n + 3) / 2;
  const d = Array.from({ length: 4 * power + 1 }, (_, i) =>
    polynomialFormula(
      coefficientX(T.pow(4).add(ring.constant(1)).pow(power), i),
    )!,
  );
  const numerator = Array(2 * n + 3).fill(0);
  numerator[2 * n + 2] = 1;
  const value = div(
    mul(mul(2, ["Sqrt", 2]), poleSum(numerator, d, coordinate)),
    b,
  );
  return poleStudy(
    value,
    [
      ["NotEqual", b, 0],
      ["Greater", ["Cos", phase], 0],
      ["Greater", ["Tan", phase], 0],
      ["HolomorphicExpression", value, "x"],
    ],
    "rationalize a double-angle square root with the square root of the tangent",
    "On the chosen real chart t=sqrt(tan(theta)), sin(theta)=t²/sqrt(1+t⁴), sqrt(sin(2theta))=sqrt(2)t/sqrt(1+t⁴) and dtheta/dt=2t/(1+t⁴). Combining these identities yields the displayed rational coefficients.",
    { degree: n, coordinate, jacobian: "2t/(1+t^4)" },
  );
}
