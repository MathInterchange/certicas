import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import { mathExpression } from "./mathjson.ts";
import type { Formula as F } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
const mul = (a: F, b: F): F => (a === 1 ? b : b === 1 ? a : ["Multiply", a, b]);
const add = (a: F, b: F): F => (a === 0 ? b : b === 0 ? a : ["Add", a, b]);
const div = (a: F, b: F): F => ["Divide", a, b];
const neg = (a: F): F => ["Negate", a];
const pow = (a: F, n: number): F =>
  n === 0 ? 1 : n === 1 ? a : ["Power", a, n];
const node = (f: F, h: string, n: number): f is readonly [string, ...F[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function factors(f: F): F[] {
  return node(f, "Multiply", 2) ? [...factors(f[1]), ...factors(f[2])] : [f];
}

export function fresnelProduct(input: F, params: readonly string[]) {
  if (
    typeof input !== "object" ||
    input[0] !== "Multiply" ||
    !JSON.stringify(input).includes('"FresnelC"')
  )
    return;
  const terms = factors(input),
    wave = terms.find((t) => node(t, "Cos", 1)),
    fresnel = terms.find((t) => node(t, "FresnelC", 1)),
    weight = terms.find((t) => node(t, "Power", 2) && t[1] === "x");
  if (
    terms.length !== 3 ||
    !wave ||
    !fresnel ||
    !weight ||
    !node(weight, "Power", 2)
  )
    return;
  const n = weight[2],
    s = fresnel[1];
  if (
    typeof n !== "number" ||
    !Number.isInteger(n) ||
    n < 2 ||
    n > 14 ||
    n % 2 ||
    !node(s, "Multiply", 2) ||
    s[2] !== "x" ||
    typeof s[1] !== "string" ||
    !params.includes(s[1]) ||
    params.includes("Pi")
  )
    return;
  const b = s[1],
    K = new SparseRing(["x", "Pi", ...params], "lex");
  const phase = expand(K, wave[1]),
    expected = expand(K, div(mul("Pi", pow(s, 2)), 2));
  if (!phase || !expected || !phase.equals(expected)) return;
  const theta = wave[1],
    C = fresnel,
    S: F = ["FresnelS", s],
    t = pow(s, 2),
    alpha = mul("Pi", t);
  // Integrate t^j sin(pi t) or t^j cos(pi t) by parts to degree zero.
  function harmonic(j: number, sine: boolean): F {
    const boundary = div(mul(pow(t, j), [sine ? "Cos" : "Sin", alpha]), "Pi");
    const rest = j ? mul(div(j, "Pi"), harmonic(j - 1, !sine)) : 0;
    return sine ? add(neg(boundary), rest) : add(boundary, neg(rest));
  }
  let E: F = 0,
    productPrimitive: F = 0,
    g: F = 1,
    cosine = true;
  const recurrence: { degree: number; integrate: string }[] = [];
  for (let k = n; k >= 2; k -= 2) {
    const j = (k - 2) / 2,
      c: F = cosine ? div(g, "Pi") : neg(div(g, "Pi"));
    recurrence.push({ degree: k, integrate: cosine ? "cos" : "sin" });
    E = add(E, mul(c, mul(pow(s, k - 1), [cosine ? "Sin" : "Cos", theta])));
    const reduced = cosine
      ? harmonic(j, true)
      : add(div(pow(t, j + 1), j + 1), harmonic(j, false));
    productPrimitive = add(productPrimitive, mul(div(c, 4), reduced));
    g = mul(c, 1 - k);
    cosine = !cosine;
  }
  const iTheta = mul("ImaginaryUnit", theta);
  const pfq = (z: F): F => [
    "HypergeometricPFQ",
    ["List", 1, 1],
    ["List", div(3, 2), 2],
    z,
  ];
  const M = mul(div(t, mul(4, "ImaginaryUnit")), [
    "Subtract",
    pfq(iTheta),
    pfq(neg(iTheta)),
  ]);
  const last = cosine ? pow(C, 2) : add(mul(C, S), M);
  const value = div(
    add(["Subtract", mul(C, E), productPrimitive], mul(div(g, 2), last)),
    pow(b, n + 1),
  );
  const premises = [
    { id: "fresnel-scale", expression: mathExpression(["NotEqual", b, 0]) },
  ];
  return {
    method: "Fresnel moment recurrence and entire hypergeometric coefficients",
    proofMethod: "Liouville positive exponential coefficient",
    premises,
    value: () => structuredClone(value),
    assess: (candidate: F): Verdict =>
      JSON.stringify(candidate) === JSON.stringify(value)
        ? {
            status: "proven",
            used: ["fresnel-scale"],
            reason:
              "In s=bx, integrate s^n cos(πs²/2) by parts down to C or S. Differentiate C·E and integrate E·cos by double angles and t=s². The final cross term uses 2∫C sin=CS+M. Kummer’s series identity gives C sin−S cos=s(Φ(1;3/2;iθ)−Φ(1;3/2;−iθ))/(2i). Termwise differentiation of s²·₂F₂(1,1;3/2,2;±iθ) supplies 2s·Φ(1;3/2;±iθ), proving M′. The series are entire.",
            artifact: { recurrence, argument: s, phase: theta },
          }
        : {
            status: "unchecked",
            reason: "The emitted moment recurrence does not verify this form.",
            open: ["fresnel_product_reduction"],
          },
    nonElementarity: (): Verdict => ({
      status: "proven",
      used: ["fresnel-scale"],
      reason:
        "Over the elementary functions of x, a derivative of an elementary function is elementary. Dividing this derivative by the nonzero elementary weight would make Fresnel C elementary on an open interval. In the exponential field with generator exp(iπs²/2), Liouville’s criterion at exponential degree +1 would require R′+iπsR=1/2 in C(s). A finite pole is impossible by its derivative order, and any nonzero polynomial yields degree at least one. Thus Fresnel C, and hence the proposed primitive, is non-elementary in x.",
      artifact: { baseField: "C(x)", specialInputsAreGenerators: false },
    }),
  };
}
