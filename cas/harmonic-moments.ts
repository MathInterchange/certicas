import { shiftedWave } from "./shifted-wave.ts";
import { SparseRing } from "./sparse.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
function factors(f: Formula): Formula[] {
  return typeof f === "object" && f[0] === "Multiply" && f.length === 3
    ? [...factors(f[1]), ...factors(f[2])]
    : [f];
}
export function harmonicMoments(input: Formula, parameters: readonly string[]) {
  if (typeof input !== "object") return;
  const quotient = input[0] === "Divide" && input.length === 3;
  const fs = factors(quotient ? input[1] : input),
    heads = ["Sin", "Cos", "Sinh", "Cosh"];
  let s = 0,
    c = 0,
    phase: Formula | undefined,
    hyper: boolean | undefined,
    weight: Formula | undefined;
  for (const f of fs) {
    const powered = typeof f === "object" && f[0] === "Power" && f.length === 3,
      wave = powered ? f[1] : f,
      degree = powered ? f[2] : 1;
    if (
      typeof wave !== "object" ||
      wave.length !== 2 ||
      !heads.includes(wave[0])
    ) {
      if (weight !== undefined || quotient) return;
      weight = f;
      continue;
    }
    if (
      typeof degree !== "number" ||
      !Number.isInteger(degree) ||
      degree < 1 ||
      degree > 12
    )
      return;
    const h = wave[0].endsWith("h");
    if (
      (phase !== undefined && !same(phase, wave[1])) ||
      (hyper !== undefined && hyper !== h)
    )
      return;
    phase = wave[1];
    hyper = h;
    if (wave[0] === "Sin" || wave[0] === "Sinh") s += degree;
    else c += degree;
  }
  if (
    phase === undefined ||
    s + c < 2 ||
    s + c > 12 ||
    (!quotient && weight === undefined)
  )
    return;
  // Expand in exp(iθ) or exp(θ). The sine count determines the parity
  // and, in the circular case, the common power of i in the coefficients.
  let fourier = [1n];
  for (let n = 0; n < s + c; n++) {
    const next = Array<bigint>(fourier.length + 2).fill(0n);
    for (const [i, v] of fourier.entries()) {
      next[i] += n < s ? -v : v;
      next[i + 2] += v;
    }
    fourier = next;
  }
  const odd = s % 2 === 1,
    sine = hyper ? "Sinh" : "Sin",
    cosine = hyper ? "Cosh" : "Cos",
    sign = hyper || Math.floor(s / 2) % 2 === 0 ? 1n : -1n;
  const plans: {
    k: number;
    coefficient: Formula;
    problem: NonNullable<ReturnType<typeof shiftedWave>>;
    primitive: Formula;
  }[] = [];
  const ring = new SparseRing(["sin", "cos"], "lex"),
    S = ring.generator("sin"),
    C = ring.generator("cos"),
    one = ring.constant(1);
  let sn = ring.constant(0),
    cs = one,
    rest = ring.constant(0);
  for (let k = 0; k <= s + c; k++) {
    const coefficient = rational(
      sign * (k ? 2n : 1n) * fourier[s + c + k],
      2n ** BigInt(s + c),
    );
    if (coefficient[0]) {
      const harmonic: Formula = [odd ? sine : cosine, mul(k, phase)];
      const f: Formula = quotient
        ? ["Divide", harmonic, input[2]]
        : mul(weight!, harmonic);
      const problem = shiftedWave(f, parameters);
      if (!problem) return;
      plans.push({
        k,
        coefficient: numberValue(coefficient),
        problem,
        primitive: problem.value(),
      });
      rest = rest.add((odd ? sn : cs).scale(coefficient));
    }
    // Independent multiple-angle recurrence in R[S,C].
    [sn, cs] = [
      sn.mul(C).add(cs.mul(S)),
      cs.mul(C).add(sn.mul(S).scale([hyper ? 1n : -1n, 1n])),
    ];
  }
  if (!plans.length) return;
  const identity = rest.sub(S.pow(s).mul(C.pow(c))).quotient(
    C.pow(2)
      .add(S.pow(2).scale([hyper ? -1n : 1n, 1n]))
      .sub(one),
  );
  if (!identity) return;
  const first = plans[0].primitive;
  if (typeof first !== "object" || first[0] !== "Which" || first.length !== 5)
    return;
  let yes: Formula = 0,
    no: Formula = 0;
  for (const { coefficient, primitive } of plans) {
    if (
      typeof primitive !== "object" ||
      primitive[0] !== "Which" ||
      !same(primitive[1], first[1]) ||
      primitive[3] !== "True"
    )
      return;
    yes = add(yes, mul(coefficient, primitive[2]));
    no = add(no, mul(coefficient, primitive[4]));
  }
  const value: Formula = ["Which", first[1], yes, "True", no];
  function assess(candidate: Formula): Verdict {
    if (
      !same(candidate, value) ||
      !plans.every((p) => p.problem.assess(p.primitive).status === "proven")
    )
      return {
        status: "unchecked",
        reason:
          "The harmonic identity or one of its weighted primitive terms is unresolved.",
        open: ["harmonic_primitive_terms"],
      };
    return {
      status: "proven",
      reason:
        "The multiple-angle recurrence verifies the harmonic expansion modulo the circle or hyperbola identity. Each submitted harmonic has a checked primitive with the same original weight. Linearity gives the claimed derivative on all admitted components.",
      artifact: {
        phase,
        sinePower: s,
        cosinePower: c,
        identityQuotient: identity!.toJSON(),
        harmonics: plans.map((p) => ({
          frequency: p.k,
          coefficient: p.coefficient,
          certificate: p.problem.assess(p.primitive).artifact,
        })),
      },
    };
  }
  return {
    method: "finite harmonic expansion of integer wave powers",
    value: () => value,
    premises: [],
    assess,
  };
}
