import { quadraticCoefficients } from "./quadratic-phase.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
function is(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === h && f.length === n + 1;
}
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const equal = (a: Formula, b: Formula): Formula => ["Equal", a, b];
const cases = (condition: Formula, yes: Formula, no: Formula): Formula => [
  "Which",
  condition,
  yes,
  "True",
  no,
];
function branches(
  f: Formula,
  condition: Formula,
): f is readonly [string, Formula, Formula, Formula, Formula] {
  return is(f, "Which", 4) && same(f[1], condition) && f[3] === "True";
}

export function gaussianPhase(input: Formula, parameters: readonly string[]) {
  if (!is(input, "Exp", 1)) return;
  const data = quadraticCoefficients(input[1], parameters);
  if (!data || !data.a.terms.length) return;
  const { q, ring, a, b, A, B, D, verifyVertex } = data;
  const root: Formula = ["Sqrt", ["Abs", A]],
    sqrtPi: Formula = ["Sqrt", "Pi"];
  const orientation = equal(A, ["Abs", A]),
    flat = equal(A, 0);
  const linear = cases(equal(B, 0), mul("x", input), div(input, B));
  const translated: Formula = ["Add", "x", div(B, mul(2, A))];
  const arg = mul(root, translated),
    offset = div(D, mul(4, A));
  const special = cases(orientation, ["Erfi", arg], ["Erf", arg]);
  const x2 = ring.generator("x").pow(2);
  const unitWave = q.equals(x2)
    ? "Erfi"
    : q.equals(x2.scale([-1n, 1n]))
      ? "Erf"
      : undefined;
  function value(): Formula {
    if (unitWave) return mul(mul(div(1, 2), [unitWave, "x"]), sqrtPi);
    return cases(
      flat,
      linear,
      div(mul(mul(sqrtPi, ["Exp", offset]), special), mul(2, root)),
    );
  }
  function assess(candidate: Formula): Verdict {
    if (unitWave) {
      const factors = (e: Formula): Formula[] =>
        is(e, "Multiply", 2) ? [...factors(e[1]), ...factors(e[2])] : [e];
      const terms = factors(candidate);
      if (
        terms.length === 3 &&
        [div(1, 2), sqrtPi, [unitWave, "x"] as Formula].every((term) =>
          terms.some((e) => same(term, e)),
        )
      )
        return {
          status: "proven",
          reason:
            "The defining derivative of the error function cancels the submitted square-root-of-pi over two coefficient and gives the input exponential.",
          artifact: { function: unitWave, phase: q.toJSON() },
        };
    }
    const open = (id: string): Verdict => ({
      status: "unchecked",
      reason: "A Gaussian derivative or parameter branch remains open.",
      open: [id],
    });
    if (
      !branches(candidate, flat) ||
      !branches(candidate[2], equal(B, 0)) ||
      !same(candidate[2][2], mul("x", input)) ||
      !same(candidate[2][4], div(input, B))
    )
      return open("affine_and_constant_gaussian");
    const term = candidate[4];
    if (
      !is(term, "Divide", 2) ||
      !same(term[2], mul(2, root)) ||
      !is(term[1], "Multiply", 2)
    )
      return open("gaussian_scale");
    const [, multiplier, functions] = term[1];
    if (
      !is(multiplier, "Multiply", 2) ||
      !same(multiplier[1], sqrtPi) ||
      !is(multiplier[2], "Exp", 1) ||
      !branches(functions, orientation) ||
      !is(functions[2], "Erfi", 1) ||
      !is(functions[4], "Erf", 1) ||
      !same(functions[2][1], functions[4][1])
    )
      return open("signed_gaussian_derivative");
    const z = functions[2][1],
      delta = multiplier[2][1];
    if (
      !is(z, "Multiply", 2) ||
      !same(z[1], root) ||
      !is(z[2], "Add", 2) ||
      z[2][1] !== "x" ||
      !is(z[2][2], "Divide", 2) ||
      !same(z[2][2][2], mul(2, A)) ||
      !is(delta, "Divide", 2) ||
      !same(delta[2], mul(4, A))
    )
      return open("gaussian_vertex");
    const failure = verifyVertex(z[2][2][1], delta[1]);
    if (failure)
      return open(
        failure === "parameters"
          ? "constant_vertex_parameters"
          : "completed_square_identity",
      );
    return {
      status: "proven",
      reason:
        "For positive curvature the Erfi derivative supplies the positive square in the exponential. For negative curvature the Erf derivative supplies the negative square. Their chain factors cancel, and the reconstructed exponent equals the input polynomial. Both zero-curvature branches have the stated derivative.",
      artifact: {
        quadraticCoefficient: A,
        linearCoefficient: B,
        identity: "(2 A x + shiftNumerator)^2 + offsetNumerator = 4 A phase",
      },
    };
  }
  return {
    value,
    assess,
    curvature: a,
    linear: b,
    method: "complete the real Gaussian square",
  };
}
export function hyperbolicPhase(input: Formula, parameters: readonly string[]) {
  if (!is(input, "Sinh", 1) && !is(input, "Cosh", 1)) return;
  const positive = gaussianPhase(["Exp", input[1]], parameters),
    negative = gaussianPhase(["Exp", ["Negate", input[1]]], parameters);
  if (!positive || !negative) return;
  const op = input[0] === "Sinh" ? "Subtract" : "Add";
  const value = (): Formula => div([op, positive.value(), negative.value()], 2);
  function assess(candidate: Formula): Verdict {
    if (
      !is(candidate, "Divide", 2) ||
      candidate[2] !== 2 ||
      !is(candidate[1], op, 2)
    )
      return {
        status: "unchecked",
        reason:
          "The submitted hyperbolic primitive lacks the two exponential components.",
        open: ["hyperbolic_components"],
      };
    const p = positive!.assess(candidate[1][1]),
      n = negative!.assess(candidate[1][2]);
    if (p.status !== "proven" || n.status !== "proven")
      return {
        status: "unchecked",
        reason:
          "A signed Gaussian component has an open derivative obligation.",
        open: [...new Set([...(p.open ?? []), ...(n.open ?? [])])],
      };
    return {
      status: "proven",
      reason:
        "The two independently checked Gaussian derivatives combine to the input by the real exponential definition of the hyperbolic function.",
      artifact: { operation: op, positive: p.artifact, negative: n.artifact },
    };
  }
  return {
    value,
    assess,
    curvature: positive.curvature,
    linear: positive.linear,
    method: "differentiate both signed Gaussian primitives",
  };
}
