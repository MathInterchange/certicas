// Continue a checked real primitive along a complex chart of the literal proposal.
import { primitiveResult, type IntegrationContext } from "./integrate.ts";
import type { Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import { makeTrace, type Receipt } from "./trace.ts";

// A scalar multiple of a logarithm has derivative c u'/u on every
// local determination. Restrict c to an explicit numerical literal.
function scalarLogArgument(value: Formula): Formula | undefined {
  if (!Array.isArray(value)) return;
  if (value[0] === "Ln" && value.length === 2) return value[1];
  if (value[0] !== "Multiply" || value.length !== 3) return;
  for (const [scalar, term] of [
    [value[1], value[2]],
    [value[2], value[1]],
  ]) {
    const rational =
      typeof scalar === "number" ||
      (Array.isArray(scalar) &&
        scalar[0] === "Divide" &&
        scalar.length === 3 &&
        typeof scalar[1] === "number" &&
        typeof scalar[2] === "number" &&
        scalar[2] !== 0);
    if (
      rational &&
      Array.isArray(term) &&
      term[0] === "Ln" &&
      term.length === 2
    )
      return term[1];
  }
}

export async function primitiveContinuation(
  input: Formula,
  value: Formula,
  raw: unknown,
  producer: Receipt,
  context: IntegrationContext = {},
) {
  const { trace: real } = await primitiveResult(
    input,
    value,
    raw,
    producer,
    context,
  );
  const step = real.steps[0];
  const variables = JSON.parse(JSON.stringify(real.context.variables));
  const x = variables.find((v: { name: string }) => v.name === "x");
  if (
    x?.membership.arguments[1].name !== "R" ||
    real.steps.length !== 1 ||
    step.assessment.status !== "proven" ||
    !("evidence" in step.assessment) ||
    step.proposal.request.relation.kind !== "derivative_equals_input"
  )
    return;
  x.membership.arguments[1].name = "C";
  const premises: Formula = [
    "List",
    ...real.context.premises.map(
      (p) => JSON.parse(p.expression.source.text) as Formula,
    ),
  ];
  const logArgument = scalarLogArgument(value);
  const spelling = JSON.stringify(value);
  const additiveLogs =
    spelling.includes('"Ln"') || spelling.includes('"LaurentPoleSum"');
  const squareRootProduct =
    Array.isArray(input) &&
    input[0] === "Power" &&
    JSON.stringify(input[2]) === '["Divide",1,2]' &&
    Array.isArray(input[1]) &&
    input[1][0] === "Multiply" &&
    Array.isArray(value) &&
    value[0] === "Multiply" &&
    Array.isArray(value[1]) &&
    value[1][0] === "Which";
  const chart: Formula =
    logArgument === undefined
      ? [
          squareRootProduct
            ? "SquareRootQuotientPath"
            : additiveLogs
              ? "AdditiveLogPrimitivePath"
              : "PrincipalPrimitivePath",
          input,
          value,
          premises,
          "x",
          [
            "List",
            0,
            ["Divide", -1, 8],
            ["Divide", 1, 8],
            ["Divide", -1, 4],
            ["Divide", 1, 4],
            ["Divide", -1, 2],
            ["Divide", 1, 2],
            -1,
            1,
            -2,
            2,
          ],
        ]
      : ["LogDerivativeTube", input, value, premises, "x", logArgument];
  const tube: Formula = ["And", ["NotEqual", ["Im", "x"], 0], chart];
  const trace = await makeTrace(
    step.proposal.request.input,
    step.proposal.value,
    raw,
    producer,
    "integrate",
    "derivative_equals_input",
    {
      status: "proven",
      used: ["primitive-chart"],
      reason:
        logArgument !== undefined
          ? "For the submitted scalar logarithm c log(u), the derivative c u′/u is holomorphic throughout the guarded connected tube. Its agreement with the source on the real interval extends by the identity theorem. At the endpoint the literal principal logarithm is holomorphic and has this derivative, including when a cut intervenes along the path."
          : squareRootProduct
            ? "The chart checks direct continuation or factors the literal answer into a square-root quotient and a reduced primitive. At both ends the nonzero quotient has constant square. The reduced derivative identity extends from its checked real germ, and multiplication by the endpoint quotient restores the submitted branch."
            : additiveLogs
              ? "At the selected real anchor the checked derivative equals the input. The source and all ordinary terms continue holomorphically along the path. An additive logarithm may change determination only with a constant multiplier and a nonvanishing analytic argument. Its derivative is single valued. The literal candidate is holomorphic at both endpoints."
              : "A listed horizontal offset selects a real anchor interval. The real receipt proves the derivative identity there. A checked straight segment connects that interval to the nonreal endpoint. Both literal expressions are holomorphic there with the same germs as on that interval. The identity theorem extends the equality of the derivative and input throughout the tube.",
      artifact: { realBinding: step.assessment.evidence.binding },
    },
    "continue the checked real derivative identity on a principal tube",
    variables,
    real.context.dictionaries,
    "x",
    [{ id: "primitive-chart", expression: mathExpression(tube) }],
    real.context.settings,
  );
  return { real, trace };
}
