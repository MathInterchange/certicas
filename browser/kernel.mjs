import { numberTheory } from "../cas/number-theory.ts";
import { coverageDisplay } from "../cas/display.mjs";
import { integrate } from "../cas/integrate.ts";
import { realAlgebra } from "../cas/real-algebra.mjs";
import { realContext } from "../cas/mathjson.ts";
import { makeTrace } from "../cas/trace.ts";
import { specialDerivative } from "../cas/special-derivative.ts";
import { realMap } from "../prototypes/guided-integration/differentiation.ts";
import { Unsupported } from "../prototypes/guided-integration/expressions.ts";
import { dispatch } from "./operations.mjs";

const mathExpression = (f) => ({
  latex: coverageDisplay(f),
  source: { syntax: "MathJSON", text: JSON.stringify(f) },
});
const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
export async function evaluate(request) {
  const { context, input, operation, variable, relation } = request;
  const { domains, settings, premises: declared } = context,
    names = Object.keys(domains);
  const premises = declared.map((p, i) => ({
    id: "p" + (i + 1),
    expression: mathExpression(p),
  }));
  const integers = names.filter((v) => domains[v] === "Z");
  const { variables, dictionaries } = realContext(
    names,
    integers,
    names.filter((v) => domains[v] === "C"),
  );
  const command =
    operation === "differentiate" ? ["D", input, variable] : input;
  let supportingProof;
  let result,
    verdict,
    method,
    raw,
    required = [];
  let receipt = {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    command: JSON.stringify(command),
    representation: "MathJSON",
    domains: names,
    premises: [],
  };
  if (operation === "integrate") {
    const inner = await integrate(input, {
      parameters: names.filter((v) => domains[v] === "R" && v !== "x"),
      integerParameters: integers,
    });
    result = inner.value;
    const step = inner.trace.steps.at(-1),
      a = step.assessment;
    if (
      inner.trace.steps.length !== 1 ||
      step.proposal.request.relation.kind !== relation ||
      !same(JSON.parse(step.proposal.value.source.text), result) ||
      !same(JSON.parse(step.proposal.request.input.source.text), input) ||
      inner.trace.context.variables.length !== names.length ||
      inner.trace.context.variables.some(
        (v) =>
          domains[v.name] !== v.membership.arguments[1].name &&
          !(domains[v.name] === "R" && v.membership.arguments[1].name === "C"),
      )
    )
      throw new Unsupported(
        "The primitive uses a different representation or domain",
      );
    receipt.command = inner.trace.context.received[0].command;
    supportingProof = step.description.params.nonElementarity;
    required = inner.trace.context.premises;
    verdict = {
      status: a.status,
      reason: a.reason,
      used: a.used,
      open: a.remaining.map((o) => o.id),
      artifact: a.evidence?.artifact,
    };
    method = a.evidence?.method ?? "primitive assessment";
    raw = JSON.parse(step.proposal.raw.text);
  } else if (operation === "differentiate") {
    const special = specialDerivative(command);
    if (special) {
      result = special.value;
      required = special.premises;
      method = special.method;
      verdict = special.assess(result);
    } else {
      if (integers.length)
        throw new Unsupported(
          "The smooth-map adapter requires real coordinates",
        );
      const map = realMap(names, [input]);
      const tree = map.partialSteps(0, variable);
      const { assessment } = map.checkPartialSteps(0, variable, tree);
      result = tree.result;
      verdict = { ...assessment, artifact: tree };
      method =
        "replay the local differentiation rules on the source expression";
    }
  } else {
    const source = {
      command: input,
      domains: Object.fromEntries(
        names.map((v) => [v, domains[v] === "R" ? "real" : "integer"]),
      ),
    };
    const direct =
      relation === "defined_and_equal" &&
      names.every((v) => domains[v] !== "C") &&
      (realAlgebra(source) ?? numberTheory(source));
    const study =
      direct || dispatch(input, domains, declared, relation) || undefined;
    if (!study)
      throw new Unsupported("No checked method applies on this domain");
    if (study.propose) {
      const proposed = await study.propose();
      result = proposed.value;
      raw = proposed.raw;
    } else result = study.value;
    verdict = study.assess(result);
    if (direct)
      method = ["FactorInteger", "IsPrime"].includes(input[0])
        ? "exact integer arithmetic and primality verification"
        : "exact polynomial comparison on the original real domain";
    else {
      if (study.relation !== relation)
        throw new Unsupported("The method checks a different relation");
      method = study.method ?? "independent exact calculation";
      // The method numbers the supplied premises premise-1, premise-2, …
      required = (verdict.used ?? []).map((id) => {
        const i = /^premise-([1-9][0-9]*)$/.exec(id)?.[1];
        if (!i || !premises[i - 1]) throw Error("Unknown proof premise");
        return { id, expression: premises[i - 1].expression };
      });
      // Record the domain on which the method checked each variable.
      const sets = { real: "R", integer: "Z", complex: "C" };
      for (const v of variables) {
        const set = sets[study.domains?.[v.name]];
        if (set) v.membership.arguments[1].name = set;
      }
    }
  }

  // Transfer the result into the caller's context only when its required
  // premises are present. Extra declarations need not enter the proof.
  const mapped = new Map(
    required.map((p) => [
      p.id,
      premises.find((q) => same(q.expression.source, p.expression.source))?.id,
    ]),
  );
  const missing = required.filter((p) => !mapped.get(p.id));
  if (missing.length || verdict.status === "refuted")
    verdict = {
      status: "unchecked",
      reason: missing.length
        ? "The proposed result requires the listed additional hypotheses."
        : "A counterexample on the supplied premises has not been validated.",
      open: missing.length
        ? missing.map((p) => p.id)
        : ["counterexample_in_context"],
    };
  else
    verdict = {
      ...verdict,
      used: (verdict.used ?? []).map((id) => {
        if (!mapped.get(id)) throw Error("Unknown proof premise");
        return mapped.get(id);
      }),
    };
  const trace = await makeTrace(
    mathExpression(command),
    mathExpression(result),
    raw ?? result,
    receipt,
    operation,
    relation,
    verdict,
    method,
    variables,
    dictionaries,
    operation === "integrate" ? variable : undefined,
    premises,
    settings,
  );
  for (const obligation of trace.steps[0].assessment.remaining) {
    const p = missing.find((p) => p.id === obligation.id);
    if (p)
      obligation.description = {
        kind: "assume",
        params: { condition: p.expression },
      };
  }
  if (supportingProof && verdict.status === "proven")
    trace.steps[0].description.params.nonElementarity = supportingProof;
  return { result, trace };
}
