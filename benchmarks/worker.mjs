import { evaluateScale } from "./i-scale.mjs";
import { evaluateG } from "./g-systems.mjs";
import { evaluateInterface } from "./interface-rur.mjs";
import { evaluateCoverage } from "./coverage-probe.mjs";
import { evaluateSurd } from "./surds.mjs";
import { evaluatePartitions } from "./partitions.mjs";
import { evaluateInvariant } from "./elimination.mjs";
import { evaluateODE, evaluateSystem } from "./ode.mjs";
import { evaluateExtension } from "./extension-factors.mjs";
import { createRequire } from "node:module";
import { readFileSync } from "node:fs";
import { factor, integerResult } from "../cas/factor.ts";
import { probablePrime } from "../prototypes/integer-factorization/dist/math.js";
const requireCE = createRequire(
  new URL(
    "../prototypes/polynomial-factorization/package.json",
    import.meta.url,
  ),
);
const version = JSON.parse(
  readFileSync(
    new URL(
      "../prototypes/polynomial-factorization/node_modules/@cortex-js/compute-engine/package.json",
      import.meta.url,
    ),
  ),
).version;

import { evaluateB } from "./polynomials.mjs";
const integerText = (v) =>
  typeof v === "number" && Number.isSafeInteger(v)
    ? String(v)
    : v && typeof v.num === "string" && /^[0-9]+$/.test(v.num)
      ? v.num
      : undefined;

async function ceFactor(n, budgetMs) {
  const { ComputeEngine } = requireCE("@cortex-js/compute-engine");
  const engine = new ComputeEngine();
  engine.timeLimit = budgetMs;
  const call = engine.box(["FactorInteger", { num: String(n) }]);
  const receipt = {
    id: "compute-engine",
    engine: "Compute Engine",
    version,
    command: JSON.stringify(call.json),
    representation: "MathJSON",
    settings: { timeLimit: budgetMs },
  };
  process.send({ attempt: receipt });
  const raw = call.evaluate().json;
  if (!Array.isArray(raw) || raw[0] !== "List") return { raw };
  const factors = [];
  for (const item of raw.slice(1)) {
    if (
      !Array.isArray(item) ||
      item.length !== 3 ||
      item[0] !== "Tuple" ||
      integerText(item[1]) === undefined ||
      !Number.isSafeInteger(item[2])
    )
      return { raw };
    factors.push([integerText(item[1]), item[2]]);
  }
  return integerResult(n, { factors, unresolved: [] }, raw, receipt);
}
import { evaluateSum } from "./sums.mjs";
import { evaluateSign } from "./assumptions.mjs";
import { evaluatePrimitive } from "./primitives.mjs";
const evaluators = new Map([
  ["coverage_probe", evaluateCoverage],
  ["scale_workload", evaluateScale],
  ["groebner_basis", evaluateG],
  ["interface_measurement", evaluateInterface],
  ["b_algebra", evaluateCoverage],
  ["periodic_sqrt", evaluateSurd],
  ["pell_solution", evaluateSurd],
  ["partition_count", evaluatePartitions],
  ["polynomial_invariant", evaluateInvariant],
  ["solve_linear_ivp", evaluateODE],
  ["solve_linear_system", evaluateSystem],
  ["factor_quadratic_field", evaluateExtension],
  ["sum_polynomial_geometric", evaluateSum],
  ["assume_simplify", evaluateSign],
  ["integrate", evaluatePrimitive],
  ["factor_polynomial", evaluateB],
]);
async function evaluate({
  source,
  mode,
  budgetMs,
  distinct,
  points,
  family,
  operation,
  parameters,
}) {
  const handler =
    evaluators.get(operation) ?? (family === "B" ? evaluateB : undefined);
  if (handler)
    return handler(
      { source, mode, distinct, points, budgetMs, parameters, family },
      () => {
        const { ComputeEngine } = requireCE("@cortex-js/compute-engine");
        const engine = new ComputeEngine();
        engine.timeLimit = budgetMs;
        return { engine, version };
      },
      (attempt) => process.send({ attempt }),
    );
  const n = BigInt(source);
  let result;
  if (mode !== "compute-engine") {
    process.send({
      attempt: {
        engine: "checked-cas",
        version: "0.1.0",
        command: "factor(" + n + ")",
        representation: "bigint",
      },
    });
    result = await factor(n);
  }
  if (
    mode === "compute-engine" ||
    (mode === "kernel-with-fallback" && result.trace.summary.status !== "valid")
  ) {
    if (result) process.send({ intermediate: result });
    result = await ceFactor(n, budgetMs);
  }
  if (!result.trace)
    return {
      outcome: "unevaluated",
      benchmarkVerdict: "unsolved",
      raw: result.raw,
    };
  const { factors, unresolved } = result.value;
  // Adapter port of the workload's product, probable-primality and distinct-count tests.
  // The trace separately requires an exact proof of each prime.
  const complete = unresolved.length === 0;
  const product = factors.reduce((a, [p, e]) => a * BigInt(p) ** BigInt(e), 1n);
  const benchmarkVerdict = !complete
    ? "unsolved"
    : product === n &&
        factors.length === distinct &&
        (family === "D" || factors.every(([p]) => probablePrime(BigInt(p))))
      ? "verified"
      : "wrong";
  return { outcome: "answer", benchmarkVerdict, ...result };
}
process.once("message", async (request) => {
  let result;
  try {
    result = await evaluate(request);
  } catch (error) {
    result = {
      outcome: "error",
      benchmarkVerdict: "error",
      error: String(error),
    };
  }
  process.send({ result }, () => process.disconnect());
});
