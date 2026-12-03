import { execFileSync } from "node:child_process";
import { modularBasisTrial } from "./modular-bases.mjs";
import { pin } from "./workload.mjs";
import {
  groebnerBenchmark,
  parseIdealPolynomial,
  reductionBudget,
  proposeGroebner,
  verifyGroebner,
} from "../cas/groebner.ts";
import { makeTrace } from "../cas/trace.ts";

function systems(text, hard) {
  const row =
    /\(name = "([a-z0-9]+)", vars = (\[[^\]]+\]),\s*(?:budget = ([0-9]+),\s*)?polys = \[([\s\S]*?)\]\),/g;
  const rows = Array.from(
    text.matchAll(row),
    ([, name, variables, seconds, polys]) => {
      if (Boolean(seconds) !== hard)
        throw Error("Unexpected time budget in pinned G system " + name);
      return {
        name,
        variables: JSON.parse(variables),
        polynomials: JSON.parse("[" + polys.trim().replace(/,$/, "") + "]"),
        ...(hard ? { budgetSeconds: Number(seconds) } : {}),
      };
    },
  );
  if (rows.length !== (hard ? 5 : 16))
    throw Error("Cannot read all pinned G systems");
  return rows;
}
export function gJobs(checkout = process.env.BENCHMARK_CHECKOUT) {
  if (!checkout)
    throw Error(
      "Set BENCHMARK_CHECKOUT to read the pinned G polynomial systems",
    );
  const blob = (path) =>
    execFileSync("git", ["-C", checkout, "show", pin + ":G_groebner/" + path], {
      encoding: "utf8",
    });
  const cases = [];
  for (const hard of [false, true]) {
    for (const system of systems(
      blob(hard ? "hard_inputs.jl" : "inputs.jl"),
      hard,
    )) {
      for (const characteristic of hard ? [0] : [0, 1073741827]) {
        const index = cases.length + 1;
        cases.push({
          id: "G" + index,
          family: "G",
          index,
          operation: "groebner_basis",
          original:
            system.name +
            " over " +
            (characteristic ? "GF(p)" : "Q") +
            (hard ? " (hard tier)" : ""),
          source: {
            variables: system.variables,
            polynomials: system.polynomials,
            characteristic,
            order: "grevlex",
          },
          ...(hard ? { upstreamBudgetSeconds: system.budgetSeconds } : {}),
        });
      }
    }
  }
  return cases;
}
const visual = (data, tex) => ({
  latex: tex,
  source: { syntax: "json", text: JSON.stringify(data) },
});
const typeset = (s) =>
  String(s)
    .replace(/(\d+)\/\/(\d+)/g, "\\frac{$1}{$2}")
    .replace(/\^(\d+)/g, "^{$1}")
    .replaceAll("*", "\\,");
export async function replayG(source, raw, receipt) {
  const assessment = verifyGroebner(source, raw);
  const ring = source.characteristic
    ? "\\mathbb F_{" + source.characteristic + "}"
    : "\\mathbb Q";
  return {
    value: raw,
    trace: await makeTrace(
      visual(
        source,
        "\\operatorname{GB}_{\\mathrm{grevlex}}\\bigl(\\langle " +
          source.polynomials.map(typeset).join(",") +
          "\\rangle \\subset " +
          ring +
          "[" +
          source.variables.join(",") +
          "]\\bigr)",
      ),
      visual(
        raw,
        Array.isArray(raw?.basis)
          ? "\\{" + raw.basis.map(typeset).join(",") + "\\}"
          : "\\text{unrecognized basis}",
      ),
      raw,
      receipt,
      "groebner_basis",
      "reduced_groebner_basis_of_ideal",
      assessment,
      raw?.degreeWitness
        ? "Graded membership identities and complete-intersection length"
        : raw?.reciprocalFactors
          ? "Reciprocal-factor quotient and exact finite-field coordinates"
          : raw?.quotientOrder
            ? "Exact quotient coordinates and standard monomial count"
            : "Buchberger criterion and both ideal inclusions",
    ),
  };
}
export async function evaluateG(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  let nativeFailure;
  if (mode !== "compute-engine") {
    const receipt = {
      id: "kernel",
      engine: "checked-cas",
      version: "0.1.0",
      command: JSON.stringify(source),
      representation: "sparse polynomials",
      settings: {
        timeLimit: budgetMs,
        solveTermBudget: reductionBudget(source),
        ...(source.characteristic === 0 && {
          crtPrimeLimit: 12,
          modularTermBudget: 24000000,
        }),
        checkTermBudget: 4 * reductionBudget(source),
      },
    };
    onAttempt(receipt);
    try {
      let raw;
      // Large square systems of quadratics are good candidates for the
      // graded bound. Keep the CRT search within the finite staircase budget.
      const degrees = source.characteristic
        ? []
        : source.polynomials.map(
            (s) =>
              parseIdealPolynomial(source, s).terms[0]?.[0].reduce(
                (a, b) => a + b,
                0,
              ) ?? 0,
          );
      const bezout = degrees.reduce((a, b) => a * b, 1);
      const preferLift =
        degrees.length === source.variables.length &&
        degrees.every((d) => d === 1 || d === 2) &&
        bezout >= 64 &&
        bezout <= 128;
      if (preferLift)
        raw = modularBasisTrial(source, {
          primeLimit: 12,
          dimensionPrime: 1073741827,
          proposeOnly: true,
        })?.proposal;
      try {
        raw ??= proposeGroebner(source);
      } catch (error) {
        const unitProduct =
          degrees.length >= 3 &&
          degrees.length <= 6 &&
          degrees.length === source.variables.length &&
          degrees.every((d, i) => d === i + 1) &&
          source.polynomials.at(-1)?.replaceAll(" ", "") ===
            source.variables.join("*") + "-1";
        if (!(error instanceof RangeError) || !unitProduct) throw error;
        const lift = modularBasisTrial(source, {
          primeLimit: 4,
          proposeOnly: true,
        })?.proposal;
        if (!lift) throw error;
        raw = { basis: lift.basis, pairs: [], unitProductChart: true };
      }
      return {
        outcome: "answer",
        benchmarkVerdict: groebnerBenchmark(source, raw),
        ...(await replayG(source, raw, receipt)),
      };
    } catch (error) {
      if (!(error instanceof RangeError)) throw error;
      nativeFailure = {
        outcome: "unsupported",
        benchmarkVerdict: "unavailable",
        stage: "native-work-limit",
        reason: error.message,
      };
      if (mode === "kernel") return nativeFailure;
      process.send?.({ intermediate: nativeFailure });
    }
  }
  const { engine, version } = createEngine();
  const operator = "GroebnerBasis",
    defined = Boolean(engine.lookupDefinition(operator)?.operator);
  return {
    outcome: "unsupported",
    benchmarkVerdict: "unavailable",
    stage: "backend-capability",
    capability: { engine: "Compute Engine", version, operator },
    reason: defined
      ? "The available adapter has no verified signature setting the requested coefficient parent, variable order and grevlex order."
      : "Compute Engine has no registered GroebnerBasis operator.",
    ...(nativeFailure ? { nativeFailure } : {}),
  };
}
