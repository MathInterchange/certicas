import { checkedRequest as nativeCoverage } from "../cas/checked-request.mjs";
export { nativeCoverage };
import { assessRurLifting } from "../cas/rur.mjs";
import { coverageDisplay } from "./coverage-display.mjs";
import { evaluateERecipe } from "./e-recipes.mjs";
import { makeTrace } from "../cas/trace.ts";
import { realContext } from "../cas/mathjson.ts";

import { translate } from "./primitives.mjs";
const symbolic = (v, display) => ({
  latex: display ?? coverageDisplay(v),
  source: { syntax: "MathJSON", text: JSON.stringify(v) },
});
const nativeReceipt = (source) => ({
  id: "kernel",
  engine: "checked-cas",
  version: "0.1.0",
  representation: "MathJSON",
  command: JSON.stringify(source.command ?? source.recipe),
});
export async function checkCoverage(
  source,
  raw,
  receipt,
  display = {},
  nativeRaw = raw,
) {
  const proposal = nativeCoverage(source);
  const domains = proposal?.domains ?? source.domains ?? {};
  const names = Object.keys(domains);
  const { variables, dictionaries } = realContext(
    names,
    names.filter((k) => domains[k] === "integer"),
  );
  for (const v of variables) {
    if (domains[v.name] === "complex") v.membership.arguments[1].name = "C";
  }
  const premises = (source.premises ?? []).map((p, i) => ({
    id: "premise-" + (i + 1),
    expression: symbolic(p, display.premises?.[i]),
  }));
  const relation = proposal?.relation ?? source.relation ?? "defined_and_equal";
  const assessment = (source.command?.[0] === "RationalUnivariateRepresentation"
    ? assessRurLifting(source, raw)
    : proposal?.assess(translate(raw))) ?? {
    status: "unchecked",
    reason:
      "The backend returned a proposal. Its requested mathematical relation remains open.",
    open: [source.relation ?? "verify_result_on_declared_domain"],
  };
  const input = {
    ...symbolic(source.command ?? source.recipe, display.input),
    source: { syntax: "json", text: JSON.stringify(source) },
  };
  const trace = await makeTrace(
    input,
    symbolic(raw, display.output),
    nativeRaw,
    receipt,
    "compute",
    relation,
    assessment,
    proposal ? "independent exact calculation" : "backend proposal",
    variables,
    dictionaries,
    undefined,
    premises,
  );
  if (
    proposal?.restriction &&
    JSON.stringify(raw) === JSON.stringify(proposal.value)
  ) {
    const { guard, branch, complement, convergenceQuery } =
      proposal.restriction;
    const restricted = { ...source, premises: [...source.premises, guard] };
    const producer = {
      id: "select-branch",
      engine: "checked-cas",
      version: "0.1.0",
      command: JSON.stringify({ select: guard, from: raw }),
      representation: "MathJSON",
      premises: restricted.premises.map((_, i) => "premise-" + (i + 1)),
    };
    const sub = await checkCoverage(restricted, branch, producer);
    const convergenceRequest = {
      ...source,
      command: convergenceQuery,
      relation: "equivalent",
    };
    const criterion = await checkCoverage(convergenceRequest, guard, {
      id: "convergence",
      engine: "checked-cas",
      version: "0.1.0",
      representation: "MathJSON",
      command: JSON.stringify(convergenceQuery),
      premises: premises.map((p) => p.id),
    });
    trace.steps[0].description = {
      kind: "integration.parameter_cases",
      params: {
        restricted: sub.trace,
        outsideFiniteRealDomain: complement,
        finiteRealIntegral: criterion.trace,
      },
    };
  }
  return { value: raw, trace };
}
export async function evaluateCoverage(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  if (mode !== "compute-engine") {
    const receipt = nativeReceipt(source);
    if (source.premises?.length) {
      receipt.premises = source.premises.map((_, i) => "premise-" + (i + 1));
      receipt.native = [
        {
          syntax: "json",
          text: JSON.stringify({
            domains: source.domains ?? {},
            premises: source.premises,
          }),
        },
      ];
    }
    onAttempt(receipt);
    const proposal = nativeCoverage(source);
    const produced = proposal?.propose ? await proposal.propose() : undefined;
    const first =
      proposal && !produced?.unsupported
        ? {
            outcome: "answer",
            benchmarkVerdict: "unverified",
            ...(await checkCoverage(
              source,
              produced?.value ?? proposal.value,
              receipt,
              {},
              produced?.raw,
            )),
          }
        : {
            outcome: "unsupported",
            benchmarkVerdict: "unavailable",
            reason:
              produced?.unsupported ??
              "No native evaluator registered for this request",
            operation: source.command?.[0] ?? source.recipe?.kind,
          };
    if (mode === "kernel" || first.trace?.summary.status === "valid")
      return first;
    process.send?.({ intermediate: first });
    if (first.outcome === "answer") {
      process.send?.({ provisional: { ...first, selectedAttempt: 0 } });
      const fallback = await evaluateExternal(
        source,
        budgetMs,
        createEngine,
        onAttempt,
      );
      if (fallback.trace?.summary.status === "valid") return fallback;
      process.send?.({ intermediate: fallback });
      return { ...first, selectedAttempt: 0 };
    }
  }
  return evaluateExternal(source, budgetMs, createEngine, onAttempt);
}
async function evaluateExternal(source, budgetMs, createEngine, onAttempt) {
  const { engine, version } = createEngine(),
    command = source.command;
  const receipt = {
    id: "compute-engine",
    engine: "Compute Engine",
    version,
    representation: "MathJSON",
    command: JSON.stringify(command ?? source.recipe),
    settings: { timeLimit: budgetMs },
  };
  const unavailable = (reason) => ({
    outcome: "unsupported",
    benchmarkVerdict: "unavailable",
    stage: "backend-capability",
    reason,
    capability: {
      engine: receipt.engine,
      version,
      operator: command?.[0] ?? source.recipe?.kind,
    },
  });
  if (source.recipe?.kind === "brusselator_jacobian") {
    onAttempt(receipt);
    const computed = evaluateERecipe(source, engine);
    const result = await checkCoverage(source, computed.raw, {
      ...receipt,
      command: JSON.stringify(computed.command),
    });
    return { outcome: "answer", benchmarkVerdict: "unverified", ...result };
  }
  if (source.unsupported || !command)
    return unavailable(
      source.unsupported ?? "No executable command for this recipe",
    );
  if (!engine.lookupDefinition(command[0])?.operator)
    return unavailable(
      "Compute Engine has no registered " + command[0] + " operator",
    );
  for (const [name, type] of Object.entries(source.domains ?? {}))
    engine.declare(name, type);
  for (const p of source.premises ?? []) {
    const status = engine.assume(p);
    if (status !== "ok" && status !== "tautology")
      return unavailable("Compute Engine assumption status: " + status);
  }
  if (source.domains || source.premises)
    receipt.native = [
      {
        syntax: "json",
        text: JSON.stringify({
          domains: source.domains ?? {},
          premises: source.premises ?? [],
        }),
      },
    ];
  receipt.premises = (source.premises ?? []).map(
    (_, i) => "premise-" + (i + 1),
  );
  onAttempt(receipt);
  const call = engine.box(command),
    result = call.evaluate(),
    raw = result.json;
  if (
    result.has("Error") ||
    (JSON.stringify(raw) === JSON.stringify(call.json) &&
      command[0] === raw?.[0]) ||
    (result.has(command[0]) &&
      [
        "Solve",
        "Integrate",
        "Limit",
        "DSolve",
        "Sum",
        "Product",
        "Series",
      ].includes(command[0]))
  )
    return { outcome: "unevaluated", raw, benchmarkVerdict: "unsolved" };
  return {
    outcome: "answer",
    benchmarkVerdict: "unverified",
    ...(await checkCoverage(source, raw, receipt, {
      input: call.latex,
      output: result.latex,
    })),
  };
}
