// An inverse is checked by transforming the submitted causal representative.
import type { Formula } from "./logarithmic.ts";
import { literal } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";
import { momentNumerator } from "./laplace.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  rational,
  times,
  plus,
  format,
  zero,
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
const opposite = ([a, b]: Rational): Rational => [-a, b];
const open = (id: string): Verdict => ({
  status: "unchecked",
  open: [id],
  reason:
    "The submitted inverse has an open support or forward-transform obligation.",
});
const causal = (t: string, from: Formula, body: Formula): Formula => [
  "Which",
  ["Less", t, from],
  0,
  "True",
  body,
];
function branch(v: unknown, t: string, from: Formula) {
  if (
    !node(v, "Which", 4) ||
    v[2] !== 0 ||
    v[3] !== "True" ||
    (!same(v[1], ["Less", t, from]) && !same(v[1], ["LessEqual", t, from]))
  )
    return;
  return v[4];
}
export function inverseLaplace(source: Record<string, unknown>) {
  let input: Formula, s: unknown, t: unknown;
  if (
    node(source.command, "InverseLaplaceTransform", 3) &&
    source.recipe === undefined
  ) {
    [, input, s, t] = source.command;
    if (
      Object.keys(source).some(
        (k) => !["command", "domains", "premises", "convention"].includes(k),
      )
    )
      return;
  } else {
    const p = source.recipe as Record<string, unknown> | undefined;
    if (
      !p ||
      p.kind !== "inverse_laplace" ||
      p.convention !== "unilateral" ||
      source.command != null ||
      Object.keys(p).some(
        (k) =>
          ![
            "kind",
            "input",
            "frequency",
            "timeVariable",
            "convention",
          ].includes(k),
      ) ||
      Object.keys(source).some(
        (k) =>
          !["recipe", "command", "domains", "premises", "unsupported"].includes(
            k,
          ),
      )
    )
      return;
    s = p.frequency;
    t = p.timeVariable;
    input = p.input as Formula;
  }
  if (
    typeof s !== "string" ||
    typeof t !== "string" ||
    s === t ||
    ![s, t].every((v) => /^[a-z][a-z0-9]*$/.test(v)) ||
    (source.convention !== undefined && source.convention !== "unilateral") ||
    (source.premises !== undefined && !same(source.premises, []))
  )
    return;
  if (
    source.domains !== undefined &&
    (!source.domains ||
      typeof source.domains !== "object" ||
      Array.isArray(source.domains) ||
      Object.entries(source.domains).some(
        ([v, d]) =>
          !((v === s && d === "complex") || (v === t && d === "real")),
      ))
  )
    return;
  const frequency = s,
    time = t,
    domains = { [s]: "complex", [t]: "real" };
  const f = translate(input);
  if (!node(f, "Divide", 2)) return;
  const S = new SparseRing([s], "lex"),
    T = new SparseRing([t], "lex");
  const baseReceipt = (a: Formula) => ({
    convention: "unilateral",
    support: ["GreaterEqual", time, 0],
    absoluteConvergence: ["Greater", ["Real", frequency], a],
    uniqueness:
      "almost everywhere among causal piecewise-continuous functions of exponential order",
  });
  if (node(f[1], "Exp", 1) && f[2] === s) {
    const exponent = expand(S, f[1][1]);
    if (!exponent || exponent.terms.some(([[j]]) => j !== 1)) return;
    const delay = opposite(exponent.terms[0]?.[1] ?? zero),
      d = literal(delay);
    if (d === undefined || delay[0] < 0n) return;
    const value = causal(t, d, 1);
    function assess(v: unknown): Verdict {
      if (branch(v, time, d!) !== 1) return open("step_height_and_delay");
      return {
        status: "proven",
        reason:
          "Integrating exp(−st) from the submitted delay to infinity gives exp(−ds)/s for Re(s)>0. The value at the jump is immaterial to this transform.",
        artifact: {
          ...baseReceipt(0),
          delay: format(delay),
          jumpValueFixedByTransform: false,
        },
      };
    }
    return { value, assess, domains };
  }
  const scale = expand(S, f[1]);
  if (scale?.terms.length !== 1 || scale.terms[0][0][0] !== 0) return;
  const k = scale.terms[0][1],
    kValue = literal(k);
  if (kValue === undefined) return;
  const isRoot = node(f[2], "Sqrt", 1),
    doubled = node(f[2], "Power", 2) && f[2][2] === 2;
  const base = expand(
    S,
    isRoot || doubled ? (f[2] as readonly [string, Formula])[1] : f[2],
  );
  if (!base || base.terms[0]?.[0][0] !== 2 || format(base.terms[0][1]) !== "1")
    return;
  const get = (j: number) => base.terms.find(([[e]]) => j === e)?.[1] ?? zero;
  const a = times(get(1), [-1n, 2n]),
    b = rationalSquareRoot(plus(get(0), opposite(times(a, a))));
  if (!b || !b[0]) return;
  const A = literal(a),
    B = literal(b);
  if (A === undefined || B === undefined) return;
  const z = S.generator(s).sub(S.constant(format(a))),
    angle = mul(B, t);
  const sin: Formula = ["Sin", angle],
    cos: Formula = ["Cos", angle],
    j0: Formula = ["BesselJ", 0, angle];
  const weight: Formula = a[0] ? ["Exp", mul(A, t)] : 1;
  let inner: Formula;
  if (isRoot) inner = mul(kValue, j0);
  else {
    const divisor = doubled ? times([2n, 1n], times(b, times(b, b))) : b;
    const c = literal(times(k, rational(divisor[1], divisor[0])));
    if (c === undefined) return;
    inner = mul(c, doubled ? ["Subtract", sin, mul(angle, cos)] : sin);
  }
  const value = causal(t, 0, mul(weight, inner));
  const modes = new SparseRing([t, "Sine", "Cosine", "Jzero", "Weight"], "lex");
  const atoms = new Map([
    [JSON.stringify(t), t],
    [JSON.stringify(sin), "Sine"],
    [JSON.stringify(cos), "Cosine"],
    [JSON.stringify(j0), "Jzero"],
  ]);
  if (a[0]) atoms.set(JSON.stringify(weight), "Weight");
  function assess(v: unknown): Verdict {
    const term = branch(v, time, 0);
    if (term === undefined) return open("causal_time_support");
    const p = expand(modes, renameAtoms(translate(term), atoms));
    if (!p || !p.terms.length) return open("transformable_time_modes");
    let u = T.constant(0),
      w = T.constant(0);
    for (const [[j, i, l, J, g], c] of p.terms) {
      if (g !== (a[0] ? 1 : 0)) return open("exponential_shift");
      if (isRoot) {
        if (
          p.terms.length !== 1 ||
          j !== 0 ||
          i + l !== 0 ||
          J !== 1 ||
          format(k) !== format(c)
        )
          return open("bessel_transform");
      } else {
        if (j > 12 || J !== 0 || i + l !== 1)
          return open("oscillatory_moments");
        const coeff = T.fromTerms([[[j], format(c)]]);
        if (i === 1) u = u.add(coeff);
        else w = w.add(coeff);
      }
    }
    const order = doubled ? 2 : 1;
    if (!isRoot) {
      const n = Math.max(
        order,
        1 + (u.terms[0]?.[0][0] ?? 0),
        1 + (w.terms[0]?.[0][0] ?? 0),
      );
      const numerator = momentNumerator(u, z, b!, "Sin", base!, n).add(
        momentNumerator(w, z, b!, "Cos", base!, n),
      );
      if (!numerator.equals(base!.pow(n - order).scale(k)))
        return open("forward_transform_identity");
    }
    return {
      status: "proven",
      reason: isRoot
        ? "The angular integral of J₀ gives the transform 1/√(z²+b²), with z=s−a. Absolute domination permits interchange on Re(z)>0; analytic continuation from positive real z fixes the square-root branch. The submitted coefficient and exponential shift recover the input."
        : "Integrating the submitted polynomial sine and cosine modes on the causal half-line gives their exponential moments. Their exact numerator on the common denominator equals the requested transform on the indicated half-plane.",
      artifact: {
        ...baseReceipt(A!),
        shift: format(a),
        frequency: format(b!),
        mode: isRoot ? "Bessel J0" : "sine and cosine moments",
        reference: "https://dlmf.nist.gov/10.22",
      },
    };
  }
  return { value, assess, domains };
}
