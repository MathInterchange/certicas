import { affineDenominators } from "./affine-denominators.ts";
import type { Formula } from "./logarithmic.ts";
import { mathExpression, realContext } from "./mathjson.ts";
import { makeTrace, type Receipt } from "./trace.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);

export function affineDenominatorStudy(
  input: Formula,
  parameters: readonly string[],
) {
  const group = affineDenominators(input, parameters);
  if (!group) return;
  const { exponent, base } = group;
  const integerGuard: Formula = ["Element", exponent, "Integers"];
  const integerDomain = (given: readonly string[]) =>
    typeof exponent === "number" ||
    (typeof exponent === "string" && given.includes(exponent));
  function value(integers: readonly string[] = []): Formula {
    const primitive = group!.value();
    return integerDomain(integers)
      ? primitive
      : ["Which", integerGuard, primitive, "True", group!.nonintegerValue()];
  }

  async function result(
    candidate: Formula,
    raw: unknown,
    receipt: Receipt,
    available: readonly Formula[] = [],
    integers: readonly string[] = [],
  ) {
    const positive: Formula = ["Greater", base, 0];
    const declarations = available.map((condition) => {
      if (same(condition, positive))
        return { id: "positive-base", expression: mathExpression(condition) };
      const guard = group!.integerPremises.find(
        (p) => p.expression.source.text === JSON.stringify(condition),
      );
      if (!guard) throw RangeError("Unknown affine-power restriction");
      return guard;
    });
    const positiveBase = declarations.some((p) => p.id === "positive-base");
    function guards(forIntegers: boolean) {
      const natural = forIntegers ? group!.integerPremises : group!.premises;
      return [
        ...new Map(
          [...natural, ...declarations]
            .filter((p) => !(positiveBase && p.id === "negative-power-domain"))
            .map((p) => [p.id, p]),
        ).values(),
      ];
    }
    const suppliedCase =
      Array.isArray(candidate) &&
      candidate.length === 5 &&
      candidate[0] === "Which" &&
      same(candidate[1], integerGuard) &&
      candidate[3] === "True";
    const selected = suppliedCase ? candidate[2] : candidate;
    const primitiveTrace = (
      names: readonly string[],
      boundValue: Formula,
      producer: Receipt,
      output: unknown,
    ) => {
      const assumeInteger = integerDomain(names),
        context = realContext(["x", ...parameters], names);
      const assessment =
        !assumeInteger && suppliedCase
          ? group!.assessSplit(selected, candidate[4])
          : group!.assess(assumeInteger ? selected : candidate, names);
      if (positiveBase && assessment.used?.includes("negative-power-domain")) {
        assessment.used = assessment.used.map((id) =>
          id === "negative-power-domain" ? "positive-base" : id,
        );
      }
      if (assumeInteger && suppliedCase && assessment.status === "proven") {
        assessment.artifact = {
          branch: integerGuard,
          derivative: assessment.artifact,
        };
      }
      return makeTrace(
        mathExpression(input),
        mathExpression(boundValue),
        output,
        producer,
        "integrate",
        "derivative_equals_input",
        assessment,
        !assumeInteger && suppliedCase
          ? "check integer pole expansions and noninteger Gauss moments"
          : group!.method,
        context.variables,
        context.dictionaries,
        "x",
        guards(assumeInteger || suppliedCase),
      );
    };
    const trace = await primitiveTrace(integers, candidate, receipt, raw);
    const context = realContext(["x", ...parameters], integers);
    const transformed = group!.rewrite();
    const rewriteReceipt: Receipt = {
      id: "partial-fractions",
      engine: "checked-cas",
      version: "0.1.0",
      command: "rewriteAffineDenominators(" + JSON.stringify(input) + ")",
      representation: "MathJSON",
    };
    const rewrite = await makeTrace(
      mathExpression(input),
      mathExpression(transformed),
      transformed,
      rewriteReceipt,
      "partial_fractions",
      "defined_and_equal",
      group!.assessRewrite(transformed),
      "clear the original affine factors",
      context.variables,
      context.dictionaries,
      "x",
      guards(false),
    );
    if (typeof exponent === "string" && !integers.includes(exponent)) {
      const names = [...integers, exponent];
      // The producer submitted the full conditional result. Selecting one
      // branch is a local operation and adds no assumptions to its receipt.
      const restrictedReceipt: Receipt = suppliedCase
        ? {
            id: "integer-branch",
            engine: "checked-cas",
            version: "0.1.0",
            representation: "MathJSON",
            command:
              "selectIntegralBranch(" + JSON.stringify(integerGuard) + ")",
            native: [
              {
                syntax: "json",
                text: JSON.stringify({
                  sourceEngine: receipt.engine,
                  version: receipt.version,
                  command: receipt.command,
                  raw,
                }),
              },
            ],
          }
        : receipt;
      const restricted = await primitiveTrace(
        names,
        selected,
        restrictedReceipt,
        suppliedCase ? selected : raw,
      );
      trace.steps[0].description = {
        kind: "integration.affine_denominator_cases",
        params: {
          rewrite,
          integerCase: restricted,
          ...(trace.summary.status !== "valid" && {
            remaining: ["Not", integerGuard],
          }),
        },
      };
    } else
      trace.steps[0].description = {
        kind: "integration.affine_denominator_cases",
        params: { rewrite },
      };
    return { value: candidate, trace };
  }
  return { value, result };
}
