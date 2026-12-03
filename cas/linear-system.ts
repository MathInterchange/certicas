import { Unsupported } from "../prototypes/guided-integration/expressions.ts";
import { SparseRing, nonzeroPoint, type SparsePolynomial } from "./sparse.ts";
import {
  differentiateX,
  expand,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { literal, type Formula } from "./logarithmic.ts";
import {
  format,
  parseCoefficient,
  plus,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { makeTrace, type Verdict, type Receipt } from "./trace.ts";
import { mathExpression, latex, realContext } from "./mathjson.ts";

export type SystemIVP = {
  variable: string;
  components: readonly string[];
  matrix: readonly (readonly (string | number)[])[];
  initial: readonly (string | number)[];
};
const timesF = (a: Formula, b: Formula): Formula =>
  a === 0 ? 0 : a === 1 ? b : ["Multiply", a, b];
const sumF = (a: Formula, b: Formula): Formula =>
  a === 0 ? b : b === 0 ? a : ["Add", a, b];
function expression(q: Rational) {
  const f = literal(q);
  if (f === undefined)
    throw RangeError("Coefficient outside expression budget");
  return f;
}
function data(input: SystemIVP) {
  const { variable: t, components, matrix, initial } = input,
    n = components.length;
  const names = [t, ...components];
  if (
    n < 1 ||
    n > 8 ||
    names.some((v) => typeof v !== "string" || !/^[a-z][a-z0-9]*$/.test(v)) ||
    new Set(names).size !== names.length ||
    initial.length !== n ||
    matrix.length !== n ||
    matrix.some((row) => row.length !== n)
  )
    throw RangeError(
      "Expected a square rational system and one initial value per component",
    );
  const A = matrix.map((row) => row.map(parseCoefficient)),
    v = initial.map(parseCoefficient);
  const lambda = times(
    A.reduce((s, row, i) => plus(s, row[i]), zero),
    rational(1n, BigInt(n)),
  );
  const R = new SparseRing([t], "lex"),
    x = R.generator(t),
    phase = timesF(expression(lambda), t);
  const ys = components.map((name): Formula => [name, t]);
  const equations = A.map(
    (row, i): Formula => [
      "Equal",
      ["D", ys[i], t],
      row.reduce<Formula>(
        (s, c, j) => sumF(s, timesF(expression(c), ys[j])),
        0,
      ),
    ],
  );
  const ics = components.map(
    (name, i): Formula => ["Equal", [name, 0], expression(v[i])],
  );
  const command: Formula = [
    "DSolve",
    ["List", ...equations, ...ics],
    ["List", ...components],
    t,
  ];
  return { A, v, lambda, R, x, phase, command };
}
export const systemCommand = (p: SystemIVP) => data(p).command;
export async function checkLinearSystem(
  input: SystemIVP,
  values: Formula[],
  receipt: Receipt,
  raw: unknown = values,
) {
  const { A, v, lambda, R, x, phase, command } = data(input);
  if (values.length !== v.length)
    throw RangeError("One proposed function per component is required");
  const lambdaT = x.scale(lambda);
  function coefficient(f: Formula): SparsePolynomial | undefined {
    if (!lambda[0] || f === 0) return expand(R, f);
    const factors: Formula[] = [];
    const flatten = (z: Formula) => {
      if (Array.isArray(z) && z[0] === "Multiply" && z.length === 3) {
        flatten(z[1]);
        flatten(z[2]);
      } else if (Array.isArray(z) && z[0] === "Negate" && z.length === 2) {
        factors.push(-1);
        flatten(z[1]);
      } else factors.push(z);
    };
    flatten(f);
    const i = factors.findIndex(
      (z) =>
        Array.isArray(z) &&
        z[0] === "Exp" &&
        z.length === 2 &&
        expand(R, z[1])?.equals(lambdaT),
    );
    if (i < 0) return;
    factors.splice(i, 1);
    return expand(
      R,
      factors.reduce<Formula>((s, z) => timesF(s, z), 1),
    );
  }
  const polynomials = values.map(coefficient);
  const obligations: Record<string, Verdict["status"]> = {
    uniqueness: "proven",
  };
  let point: Verdict["point"];
  for (let i = 0; i < v.length; i++) {
    const y = input.components[i],
      p = polynomials[i];
    obligations["regularity." + y] = p ? "proven" : "unchecked";
    const initial = p?.terms.find(([e]) => e[0] === 0)?.[1] ?? zero;
    const ic = p
      ? format(initial) === format(v[i])
        ? "proven"
        : "refuted"
      : "unchecked";
    obligations["initial_value." + y] = ic;
    if (ic === "refuted")
      point = { [input.variable]: { numerator: "0", denominator: "1" } };
    let residual = p ? differentiateX(p).add(p.scale(lambda)) : undefined;
    for (const [j, a] of A[i].entries())
      if (residual && a[0]) {
        const term = polynomials[j];
        residual = term ? residual.sub(term.scale(a)) : undefined;
      }
    obligations["residual." + y] = !residual
      ? "unchecked"
      : residual.terms.length
        ? "refuted"
        : "proven";
    if (residual?.terms.length && !point) point = nonzeroPoint(residual);
  }
  const open = Object.keys(obligations).filter(
    (k) => obligations[k] === "unchecked",
  );
  const verdict: Verdict = point
    ? {
        status: "refuted",
        point,
        reason:
          "An exact component residual or initial value disagrees at the recorded rational point.",
      }
    : open.length
      ? {
          status: "unchecked",
          reason:
            "Some component functions lie outside the checked exponential-polynomial representation.",
        }
      : {
          status: "proven",
          reason:
            "Every component is smooth on the real line. Differentiation recovers the matrix system coefficient by coefficient and evaluation at zero recovers each datum. A constant matrix is globally Lipschitz, giving uniqueness.",
        };
  verdict.open = open;
  verdict.artifact = { obligations, exponentialPhase: phase };
  const { variables, dictionaries } = realContext([input.variable]);
  const trace = await makeTrace(
    {
      latex:
        "X'=" +
        matrixLatex(A.map((row) => row.map(expression))) +
        "X,\\quad X(0)=" +
        matrixLatex(v.map((q) => [expression(q)])),
      source: { syntax: "MathJSON", text: JSON.stringify(command) },
    },
    {
      latex: matrixLatex(values.map((f) => [f])),
      source: { syntax: "MathJSON", text: JSON.stringify(["List", ...values]) },
    },
    raw,
    receipt,
    "solve_ivp",
    "unique_initial_value_solution",
    verdict,
    "verify every component and initial value of the constant matrix system",
    variables,
    dictionaries,
    input.variable,
  );
  trace.steps[0].description = {
    kind: "differential_equation.linear_system",
    params: { obligations },
  };
  return { value: values, trace };
}
function matrixLatex(rows: Formula[][]) {
  return (
    "\\begin{pmatrix}" +
    rows.map((r) => r.map(latex).join("&")).join("\\\\") +
    "\\end{pmatrix}"
  );
}
export async function solveLinearSystem(input: SystemIVP) {
  const { A, v, lambda, phase, R, x } = data(input),
    n = v.length;
  const polys = v.map(() => R.constant(0));
  let current = v;
  // Coefficients of exp((A-lambda I)t) v; terminate only when its tail is zero.
  for (let k = 0; k < n && current.some((c) => c[0]); k++) {
    const power = x.pow(k);
    current.forEach((c, i) => {
      polys[i] = polys[i].add(power.scale(c));
    });
    current = A.map((row, i) =>
      times(
        row.reduce(
          (s, a, j) => plus(s, times(a, current[j])),
          times([-lambda[0], lambda[1]], current[i]),
        ),
        rational(1n, BigInt(k + 1)),
      ),
    );
  }
  if (current.some((c) => c[0]))
    throw new Unsupported(
      "The shifted matrix does not annihilate the data in the supported finite expansion",
    );
  const values = polys.map((p) => {
    const f = polynomialFormula(p);
    if (f === undefined)
      throw RangeError("Component exceeds the expression budget");
    return lambda[0] ? timesF(f, ["Exp", phase]) : f;
  });
  return checkLinearSystem(input, values, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    representation: "rational matrix and initial vector",
    command: "solveLinearSystem(" + JSON.stringify(input) + ")",
  });
}
