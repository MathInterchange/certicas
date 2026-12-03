// Real Jacobi functions use the parameter m = k² throughout.
import { realOdeRequest, secondOrderPolynomial } from "./real-ode-request.ts";
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  rational,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const sq = (a: Formula): Formula => ["Power", a, 2];
const open = (key: string): Verdict => ({
  status: "unchecked",
  open: [key],
  reason:
    "A domain, differential-equation or initial-data obligation remains open.",
});
function other(v: unknown, op: string, known: Formula): Formula | undefined {
  if (!node(v, op, 2)) return;
  if (same(v[1], known)) return v[2];
  if (same(v[2], known)) return v[1];
}
function duffing(x: string, A: Formula, c: Rational, d: Rational) {
  const linear = literal(c),
    cubic = literal(d);
  if (linear === undefined || cubic === undefined || c[0] <= 0n || d[0] <= 0n)
    return;
  const omega: Formula = ["Add", linear, mul(cubic, sq(A))];
  const m: Formula = ["Divide", mul(cubic, sq(A)), mul(2, omega)];
  const value = mul(A, ["JacobiCN", mul(["Sqrt", omega], x), m]);
  const scalar = typeof A === "string" ? A : "Pi";
  const K = new SparseRing([scalar], "lex");
  // Only the declared scalar amplitude may enter these polynomials.
  const symbols = new Map([[JSON.stringify(scalar), scalar]]);
  const read = (v: Formula) => expand(K, renameAtoms(translate(v), symbols));
  const target = read(A)!,
    expectedOmega = read(omega)!;
  function assess(v: unknown): Verdict {
    const parsed = translate(v);
    const wave =
      A === 1 && node(parsed, "JacobiCN", 2)
        ? parsed
        : node(parsed, "Multiply", 2)
          ? [parsed[1], parsed[2]].find((t) => node(t, "JacobiCN", 2))
          : undefined;
    if (!node(wave, "JacobiCN", 2) || !node(wave[2], "Divide", 2))
      return open("jacobi_cn_mode");
    const amplitude = node(parsed, "Multiply", 2)
      ? other(parsed, "Multiply", wave)
      : 1;
    const amp = amplitude === undefined ? undefined : read(amplitude);
    const speed = other(wave[1], "Multiply", x);
    if (!amp || !node(speed, "Sqrt", 1))
      return open("initial_amplitude_and_real_frequency");
    const W = read(speed[1]),
      N = read(wave[2][1]),
      M = read(wave[2][2]);
    if (!W?.equals(expectedOmega) || !N || !M || !M.terms.length)
      return open("positive_frequency_and_regular_parameter");
    // A cross multiplication is sound only after excluding poles in M.
    const c0 = expectedOmega.terms.at(-1)?.[1],
      m0 = M.terms.at(-1)?.[1];
    if (
      !c0 ||
      !m0 ||
      !M.equals(expectedOmega.scale(times(m0, rational(c0[1], c0[0]))))
    )
      return open("elliptic_parameter_denominator");
    if (!amp.equals(target)) return open("initial_displacement");
    const wN = W.mul(N).scale([2n, 1n]);
    const linearResidual = M.scale(c).sub(W.mul(M)).add(wN);
    const cubicResidual = M.mul(amp.pow(2)).scale(d).sub(wN);
    if (linearResidual.terms.length || cubicResidual.terms.length)
      return open("duffing_residual");
    return {
      status: "proven",
      reason:
        "The cn differential equation annihilates both polynomial residual coefficients. The frequency is positive and the parameter is in [0,1/2), so the solution is real and smooth for all time. At zero cn is one with zero derivative. Local uniqueness for the polynomial vector field extends along this global solution.",
      artifact: {
        domain: "real line",
        parameterConvention: "m",
        parameterRange: "0 ≤ m < 1/2",
        frequencySquared: omega,
        normalizedResidual: [0, 0],
        initialDisplacement: A,
        initialVelocity: 0,
        identity: "https://dlmf.nist.gov/22.13",
      },
    };
  }
  return { value, assess };
}
function pendulum(x: string, A: Formula, gravity: Rational) {
  const g = literal(gravity);
  if (g === undefined || gravity[0] <= 0n) return;
  const closed = expand(new SparseRing(["Pi"], "lex"), A);
  if (
    closed &&
    (!closed.terms.length ||
      (closed.terms.length === 1 &&
        closed.terms[0][0][0] === 1 &&
        closed.terms[0][1][1] === 1n))
  ) {
    return {
      value: A,
      assess: (v: unknown): Verdict =>
        same(A, v)
          ? {
              status: "proven",
              reason:
                "At an integer multiple of π the sine force is zero. The constant solution has the prescribed displacement and zero velocity; uniqueness holds on the real line.",
              artifact: {
                domain: "real line",
                equilibrium: A,
                initialVelocity: 0,
              },
            }
          : open("equilibrium_and_initial_data"),
    };
  }
  const half: Formula = ["Divide", A, 2],
    k: Formula = ["Sin", half],
    cosine: Formula = ["Cos", half];
  const m = sq(k),
    phase = g === 1 ? x : mul(["Sqrt", g], x);
  const u = mul(k, ["JacobiCD", phase, m]);
  const factor = mul(2, ["Sign", cosine]);
  const value: Formula = [
    "Which",
    ["Equal", cosine, 0],
    A,
    "True",
    ["Add", A, mul(factor, ["Subtract", ["Arcsin", u], ["Arcsin", k]])],
  ];
  function assess(v: unknown): Verdict {
    if (
      !node(v, "Which", 4) ||
      v[3] !== "True" ||
      !same(v[1], ["Equal", cosine, 0]) ||
      !same(v[2], A)
    )
      return open("upright_equilibrium");
    const correction = other(v[4], "Add", A);
    const angles = other(correction, "Multiply", factor);
    if (
      !node(angles, "Subtract", 2) ||
      !same(angles[2], ["Arcsin", k]) ||
      !node(angles[1], "Arcsin", 1)
    )
      return open("initial_angle_and_orientation");
    const cd = other(angles[1][1], "Multiply", k);
    if (!node(cd, "JacobiCD", 2) || !same(cd[1], phase) || !same(cd[2], m))
      return open("elliptic_parameter_and_time_scale");
    return {
      status: "proven",
      reason:
        "At cos(A/2)=0 the constant solution satisfies both data. Else u=sin(A/2) cd has |u|<1, u′²=g(m−u²)(1−u²), and u″=g(2u³−(1+m)u). Differentiating the submitted arcsine yields y″=−2g sign(cos(A/2)) u√(1−u²)=−g sin(y). At zero cd equals one with zero derivative. The sine vector field gives uniqueness on the whole real line.",
      artifact: {
        domain: "real line",
        equilibrium: ["Equal", cosine, 0],
        parameterConvention: "m",
        regularParameter: m,
        parameterRange: "0 ≤ m < 1",
        timeScaleSquared: g,
        initialDisplacement: A,
        initialVelocity: 0,
        identity: "https://dlmf.nist.gov/22.13",
      },
    };
  }
  return { value, assess };
}
export function restOscillator(source: Record<string, unknown>) {
  const request = realOdeRequest(source, true);
  if (!request || request.initial.length !== 2) return;
  const { x, y, initial, eq } = request;
  const position = initial.find(
    (v) => node(v, "Equal", 2) && same(v[1], [y, 0]),
  );
  if (
    !node(position, "Equal", 2) ||
    !initial.some((v) =>
      same(v, ["Equal", ["Apply", ["Derivative", y, 1], 0], 0]),
    )
  )
    return;
  const A: Formula = translate(position[2]);
  const symbolic =
    typeof A === "string" && A !== x && A !== y && /^[a-z][a-z0-9]*$/.test(A);
  if (!symbolic && !expand(new SparseRing(["Pi"], "lex"), A)) return;
  const jets = secondOrderPolynomial(request);
  const scale = jets?.terms.find(([e]) => same(e, [0, 0, 0, 1]))?.[1];
  let study;
  if (jets && scale && jets.terms.length === 3) {
    const c = jets.terms.find(([e]) => same(e, [0, 1, 0, 0]))?.[1],
      d = jets.terms.find(([e]) => same(e, [0, 3, 0, 0]))?.[1];
    if (c && d) {
      const inv = rational(scale[1], scale[0]);
      study = duffing(x, A, times(c, inv), times(d, inv));
    }
  } else {
    const amp = [y, x],
      dd = ["D", ["D", amp, x], x],
      sine = ["Sin", amp];
    const K = new SparseRing(["DD", "S"], "lex");
    const op = expand(
      K,
      renameAtoms(
        translate(["Subtract", eq[1], eq[2]]),
        new Map([
          [JSON.stringify(dd), "DD"],
          [JSON.stringify(sine), "S"],
        ]),
      ),
    );
    if (op?.terms.length !== 2) return;
    const a = op.terms.find(([e]) => same(e, [1, 0]))?.[1],
      b = op.terms.find(([e]) => same(e, [0, 1]))?.[1];
    if (a && b) study = pendulum(x, A, times(b, rational(a[1], a[0])));
  }
  if (!study) return;
  const { assess, value } = study;
  function post(candidate: Formula): Formula[] {
    const yx = [y, x],
      dy = ["D", yx, x],
      ddy = ["D", dy, x];
    const sampled = (at: Formula, order: number): Formula => [
      "CoverageDerivativeAt",
      candidate,
      x,
      at,
      order,
    ];
    function substitute(v: Formula): Formula {
      if (same(v, ddy)) return sampled(x, 2);
      if (same(v, dy)) return sampled(x, 1);
      if (same(v, yx)) return candidate;
      return typeof v === "object" ? [v[0], ...v.slice(1).map(substitute)] : v;
    }
    return [
      substitute(["Subtract", eq[1], eq[2]]),
      ["Subtract", sampled(0, 0), A],
      sampled(0, 1),
    ];
  }
  return {
    value,
    assess,
    domains: symbolic ? { [A as string]: "real" } : {},
    post,
  };
}
