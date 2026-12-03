import { checkSurd, solveSurd, surdCommand } from "../cas/periodic-sqrt.ts";
export const surdJobs = ["pell_solution", "periodic_sqrt"].map(
  (operation, i) => ({
    id: "E" + (85 + i),
    index: 85 + i,
    family: "E",
    operation,
    source: { operation, radicand: 61 },
  }),
);
function decode(p, raw) {
  if (!Array.isArray(raw) || raw[0] !== "List") return;
  if (
    p.operation === "periodic_sqrt" &&
    raw.length > 1 &&
    raw.slice(1).every(Number.isSafeInteger)
  )
    return { prefix: raw.slice(1) };
  if (p.operation === "pell_solution") {
    // Solve returns a list of solutions; accept only exact integer pairs in
    // the order of the two declared unknowns.
    for (const pair of raw.slice(1)) {
      if (
        !Array.isArray(pair) ||
        !["Tuple", "List"].includes(pair[0]) ||
        pair.length !== 3
      )
        continue;
      const exact = pair
        .slice(1)
        .map((v) =>
          Number.isSafeInteger(v)
            ? String(v)
            : typeof v?.num === "string" && /^-?\d+$/.test(v.num)
              ? v.num
              : undefined,
        );
      if (exact.every((v) => v !== undefined))
        return { x: exact[0], y: exact[1] };
    }
  }
}
export function replaySurd(p, raw, receipt) {
  const v = receipt.engine === "checked-cas" ? raw : decode(p, raw);
  if (v === undefined) throw Error("Unrecognized surd proposal");
  return checkSurd(p, v, receipt, raw);
}
export async function evaluateSurd(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  const pell = source.operation === "pell_solution";
  let r;
  if (mode !== "compute-engine") {
    r = await solveSurd(source);
    onAttempt(r.trace.context.received[0]);
  }
  if (
    !r ||
    (mode === "kernel-with-fallback" && r.trace.summary.status !== "valid")
  ) {
    if (r) process.send({ intermediate: r });
    const { engine, version } = createEngine();
    if (pell) {
      engine.declare("x", "integer");
      engine.declare("y", "integer");
    }
    const command = engine.box(surdCommand(source));
    const receipt = {
      id: "compute-engine",
      engine: "Compute Engine",
      version,
      representation: "MathJSON",
      command: JSON.stringify(command.json),
      settings: { timeLimit: budgetMs },
      ...(pell
        ? {
            native: [
              {
                syntax: "json",
                text: JSON.stringify({
                  declarations: { x: "integer", y: "integer" },
                }),
              },
            ],
          }
        : {}),
    };
    onAttempt(receipt);
    const result = command.evaluate(),
      raw = result.json;
    if (result.has(pell ? "Solve" : "ContinuedFraction") || result.has("Error"))
      return { outcome: "unevaluated", raw, benchmarkVerdict: "unsolved" };
    if (!decode(source, raw))
      return { outcome: "unevaluated", raw, benchmarkVerdict: "unverified" };
    r = await replaySurd(source, raw, receipt);
  }
  if (source.radicand !== 61) throw Error("Unknown E85/E86 fixture");
  const v = r.value;
  // E86 searches the printed digits; a finite approximation can pass that
  // test even though it supplies no exact period.
  let benchmarkVerdict;
  if (pell) {
    const x = BigInt(v.x),
      y = BigInt(v.y);
    benchmarkVerdict =
      x > 1n && y > 0n && x * x - 61n * y * y === 1n ? "verified" : "wrong";
  } else {
    const digits = JSON.stringify(v.prefix ?? [v.head, v.period]);
    benchmarkVerdict = /7[,;\[]+1,4,3,1,2,2,1,3,4,1,14/.test(digits)
      ? "verified"
      : "unverified";
  }
  return {
    outcome: "answer",
    benchmarkVerdict,
    benchmarkEvidence: {
      verifier: pell ? "E85 positive integer residual" : "E86 displayed digits",
    },
    ...r,
  };
}
