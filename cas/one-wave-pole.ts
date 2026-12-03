// Partial fractions in w = sin θ or cos θ at 0 and A+B w, including collisions.
import { type Formula } from "./logarithmic.ts";
import { SparsePolynomial, SparseRing } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { affineTrigPole } from "./affine-trigonometric-pole.ts";
import { trigLaurent } from "./trig-laurent.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const pow = (v: Formula, k: number): Formula =>
  k === 0 ? 1 : k === 1 ? v : ["Power", v, k];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
const divide = (a: Formula, b: Formula): Formula =>
  b === 1 ? a : ["Divide", a, b];
const branch = (v: Formula, yes: Formula, no: Formula): Formula =>
  typeof v === "number"
    ? v === 0
      ? yes
      : no
    : ["Which", ["Equal", v, 0], yes, "True", no];
function binomial(n: number, k: number) {
  let x = 1n;
  for (let i = 1; i <= k; i++) x = (x * BigInt(n + 1 - i)) / BigInt(i);
  return x;
}
const names = ["Sin", "Cos", "Csc", "Sec", "Tan", "Cot"];
const slots = ["waveS", "waveC", "waveI", "waveJ"];

export function oneWavePole(input: Formula, parameters: readonly string[]) {
  if (
    typeof input !== "object" ||
    input[0] !== "Divide" ||
    input.length !== 3 ||
    parameters.some((p) => slots.includes(p))
  )
    return;
  const raw = input[2],
    powered = typeof raw === "object" && raw[0] === "Power" && raw.length === 3;
  const order = powered ? raw[2] : 1,
    factor = powered ? raw[1] : raw;
  if (
    typeof order !== "number" ||
    !Number.isInteger(order) ||
    order < 1 ||
    order > 5 ||
    typeof factor !== "object" ||
    factor.length !== 3 ||
    !["Add", "Subtract"].includes(factor[0])
  )
    return;
  const ring = new SparseRing([...slots, ...parameters], "lex"),
    one = ring.constant(1);
  let picked:
    | {
        offset: Formula;
        scale: Formula;
        axis: number;
        reciprocal: boolean;
        theta: Formula;
      }
    | undefined;
  for (let i = 1; i <= 2; i++) {
    const term = factor[i],
      constant = factor[3 - i];
    if (!expand(ring, constant) || typeof term !== "object") continue;
    const product = term[0] === "Multiply" && term.length === 3;
    for (const [w, k] of product
      ? [
          [term[1], term[2]],
          [term[2], term[1]],
        ]
      : [[term, 1 as Formula]]) {
      if (
        typeof w !== "object" ||
        w.length !== 2 ||
        !names.slice(0, 4).includes(w[0]) ||
        !expand(ring, k)
      )
        continue;
      const sign = (v: Formula, pos: number): Formula =>
        factor[0] === "Subtract" && pos === 2 ? ["Negate", v] : v;
      picked = {
        offset: sign(constant, 3 - i),
        scale: sign(k, i),
        axis: names.indexOf(w[0]) % 2,
        reciprocal: names.indexOf(w[0]) >= 2,
        theta: w[1],
      };
    }
  }
  if (!picked) return;
  // Only original parameter names may enter the coefficient ring.
  function declared(f: Formula): boolean {
    return typeof f === "string"
      ? parameters.includes(f) || f === "x"
      : typeof f === "number" || f.slice(1).every(declared);
  }
  if (!declared(input)) return;
  const { theta, axis, reciprocal } = picked,
    a = reciprocal ? picked.scale : picked.offset,
    b = reciprocal ? picked.offset : picked.scale;
  const W: Formula = [names[axis], theta],
    A = expand(ring, a)!,
    B = expand(ring, b)!;
  const guards = new Set<number>(reciprocal ? [axis] : []);
  const wavePowers = [
    [1, 0],
    [0, 1],
    [-1, 0],
    [0, -1],
    [1, -1],
    [-1, 1],
  ];
  function encode(f: Formula): Formula | undefined {
    if (typeof f !== "object") return f;
    const power = f[0] === "Power" && f.length === 3,
      w = power ? f[1] : f,
      k = power ? f[2] : 1;
    if (
      typeof w === "object" &&
      names.includes(w[0]) &&
      w.length === 2 &&
      same(w[1], theta)
    ) {
      if (
        typeof k !== "number" ||
        !Number.isInteger(k) ||
        k === 0 ||
        Math.abs(k) > 12
      )
        return;
      let v: Formula = 1;
      for (const [i, n] of wavePowers[names.indexOf(w[0])].entries()) {
        if (n < 0 || n * k < 0) guards.add(i);
        if (n) v = mul(v, pow(slots[i + (n * k < 0 ? 2 : 0)], Math.abs(n * k)));
      }
      return v;
    }
    const args = f.slice(1).map(encode);
    if (args.some((v) => v === undefined)) return;
    return [f[0], ...(args as Formula[])];
  }
  const encoded = encode(input[1]),
    P = encoded === undefined ? undefined : expand(ring, encoded);
  if (!P || !P.terms.length) return;
  const coefficients = new Map<number, SparsePolynomial>();
  for (const [exps, c] of P.terms) {
    const n = exps[axis] - exps[axis + 2] + (reciprocal ? order : 0),
      j = exps[1 - axis] - exps[3 - axis];
    if (j < 0 || j % 2 || Math.abs(n) + j > 14) return;
    const coefficient = new SparsePolynomial(ring, [
      [exps.map((v, i) => (i < 4 ? 0 : v)), c],
    ]);
    // The complementary wave occurs only to an even power.
    for (let k = 0; k <= j / 2; k++) {
      const d = n + 2 * k,
        v = coefficient.scale([binomial(j / 2, k) * (k % 2 ? -1n : 1n), 1n]);
      coefficients.set(d, (coefficients.get(d) ?? ring.constant(0)).add(v));
    }
  }
  const ns = [...coefficients.keys()],
    neg = Math.max(0, ...ns.map((n) => -n)),
    pos = Math.max(0, ...ns),
    aPower = neg ? neg + order - 1 : 0,
    common = A.pow(aPower).mul(B.pow(pos)),
    Z = ring.generator(slots[axis]),
    D = A.add(B.mul(Z));
  if (!common.terms.length) return;
  type Part = { pole: boolean; n: number; coefficient: SparsePolynomial };
  const parts = new Map<string, Part>();
  function append(pole: boolean, n: number, v: SparsePolynomial) {
    const key = (pole ? "pole" : "wave") + n;
    parts.set(key, {
      pole,
      n,
      coefficient: (parts.get(key)?.coefficient ?? ring.constant(0)).add(v),
    });
  }
  for (const [n, p] of coefficients) {
    if (n >= 0)
      for (let j = 0; j <= n; j++) {
        const v = p
          .scale([binomial(n, j) * ((n - j) % 2 ? -1n : 1n), 1n])
          .mul(A.pow(aPower + n - j))
          .mul(B.pow(pos - n));
        if (j < order) append(true, order - j, v);
        else
          for (let h = 0; h <= j - order; h++)
            append(
              false,
              h,
              v
                .scale([binomial(j - order, h), 1n])
                .mul(A.pow(j - order - h))
                .mul(B.pow(h)),
            );
      }
    else {
      const i = -n;
      for (let j = 0; j < i; j++)
        append(
          false,
          j - i,
          p
            .scale([binomial(order + j - 1, j) * (j % 2 ? -1n : 1n), 1n])
            .mul(B.pow(pos + j))
            .mul(A.pow(aPower - order - j)),
        );
      for (let j = 0; j < order; j++)
        append(
          true,
          order - j,
          p
            .scale([binomial(i + j - 1, j) * (i % 2 ? -1n : 1n), 1n])
            .mul(B.pow(pos + i))
            .mul(A.pow(aPower - i - j)),
        );
    }
  }
  const basisProofs: Verdict[] = [],
    primitives = new Map<string, Formula>();
  function primitive(pole: boolean, n: number): Formula | undefined {
    if (!n) return "x";
    const key = (pole ? "pole" : "wave") + n;
    if (primitives.has(key)) return primitives.get(key);
    const inner = pole
      ? affineTrigPole(divide(1, pow(add(a, mul(b, W)), n)), parameters)
      : trigLaurent(pow(W, n), parameters);
    const v = inner?.value();
    if (v === undefined) return;
    const proof = inner!.assess(v);
    if (proof.status !== "proven") return;
    primitives.set(key, v);
    basisProofs.push(proof);
    return v;
  }
  let general: Formula = 0,
    constant: Formula = 0,
    coincident: Formula = 0,
    recovered = ring.constant(0),
    target = ring.constant(0);
  for (const { n, pole, coefficient } of parts.values()) {
    if (!coefficient.terms.length) continue;
    const f = primitive(pole, n),
      g = polynomialFormula(coefficient);
    if (f === undefined || g === undefined) return;
    general = add(general, mul(g, f));
    recovered = recovered.add(
      coefficient
        .mul(Z.pow(neg + (pole ? 0 : n)))
        .mul(D.pow(order - (pole ? n : 0))),
    );
  }
  for (const [n, p] of coefficients) {
    const f = primitive(false, n),
      g = primitive(false, n - order),
      h = polynomialFormula(p);
    if (f === undefined || g === undefined || h === undefined) return;
    constant = add(constant, mul(h, f));
    coincident = add(coincident, mul(h, g));
    target = target.add(p.mul(Z.pow(neg + n)).mul(common));
  }
  const multiplier = polynomialFormula(common);
  if (multiplier === undefined || !target.equals(recovered)) return;
  const value = branch(
    b,
    divide(constant, pow(a, order)),
    branch(a, divide(coincident, pow(b, order)), divide(general, multiplier)),
  );
  const premises = [
    ...[...guards]
      .sort()
      .map((i) => ({
        id: i ? "cosine-nonzero" : "sine-nonzero",
        expression: mathExpression(["NotEqual", [names[i], theta], 0]),
      })),
    { id: "source-pole", expression: mathExpression(["NotEqual", factor, 0]) },
  ];
  function assess(candidate: Formula): Verdict {
    if (!same(candidate, value))
      return {
        status: "unchecked",
        reason:
          "The submitted partial fractions or a colliding-pole branch differ.",
        open: ["one_wave_pole_derivative"],
      };
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      reason:
        "Clearing both poles reconstructs the original Laurent numerator using the circle identity. Constant denominators and coincident poles are checked separately. Differentiating each wave power and reciprocal moment recovers its partial fraction.",
      artifact: {
        wave: W,
        order,
        genericMultiplier: multiplier,
        clearedNumerator: recovered.toJSON(),
        innerCertificates: basisProofs.map((p) => p.artifact),
      },
    };
  }
  return {
    method: "partial fractions at a wave zero and an affine trigonometric pole",
    value: () => value,
    premises,
    assess,
  };
}
