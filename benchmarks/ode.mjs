import {
  solveLinearIVP,
  checkLinearIVP,
  linearIVPInput,
} from "../cas/linear-ivp.ts";
import { translate } from "./primitives.mjs";
export const odeJob = {
  id: "D8",
  family: "D",
  index: 8,
  operation: "solve_linear_ivp",
  original: "desolve y'=-2y, y(0)=1",
  parameters: ["t"],
  source: {
    variable: "t",
    dependent: "y",
    coefficient: [-2],
    initialAt: 0,
    initialValue: 1,
  },
};
function rhs(source, raw) {
  if (!Array.isArray(raw) || raw.length !== 2 || raw[0] !== "List") return;
  const eq = raw[1];
  if (
    !Array.isArray(eq) ||
    eq[0] !== "Equal" ||
    eq.length !== 3 ||
    JSON.stringify(eq[1]) !==
      JSON.stringify([source.dependent, source.variable])
  )
    return;
  return translate(eq[2]);
}
export async function replayODE(source, raw, receipt) {
  const candidate = receipt.engine === "checked-cas" ? raw : rhs(source, raw);
  if (candidate === undefined)
    throw Error("Missing explicit scalar solution in recorded proposal");
  return checkLinearIVP(source, candidate, receipt, raw);
}
export async function evaluateODE(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  if (mode !== "compute-engine") {
    const first = await solveLinearIVP(source);
    onAttempt(first.trace.context.received[0]);
    if (mode === "kernel" || first.trace.summary.status === "valid")
      return { outcome: "answer", ...first };
    process.send({ intermediate: first });
  }
  const { engine, version } = createEngine(),
    command = engine.box(linearIVPInput(source).command);
  const receipt = {
    id: "compute-engine",
    engine: "Compute Engine",
    version,
    representation: "MathJSON",
    command: JSON.stringify(command.json),
    settings: { timeLimit: budgetMs },
  };
  onAttempt(receipt);
  const result = command.evaluate(),
    raw = result.json;
  if (
    result.has("DSolve") ||
    result.has("Error") ||
    rhs(source, raw) === undefined
  )
    return { outcome: "unevaluated", benchmarkVerdict: "unsolved", raw };
  return { outcome: "answer", ...(await replayODE(source, raw, receipt)) };
}

export const systemJob = {
  id: "E74",
  family: "E",
  index: 74,
  operation: "solve_linear_system",
  source: {
    variable: "t",
    components: ["u", "v", "w"],
    matrix: [
      [1, 1, 0],
      [0, 1, 1],
      [0, 0, 1],
    ],
    initial: [1, 1, 1],
  },
};
import {
  solveLinearSystem,
  checkLinearSystem,
  systemCommand,
} from "../cas/linear-system.ts";
function components(source, raw) {
  if (
    !Array.isArray(raw) ||
    raw[0] !== "List" ||
    raw.length !== source.components.length + 1
  )
    return;
  const ordered = source.components.map(
    (name) =>
      raw
        .slice(1)
        .find(
          (eq) =>
            Array.isArray(eq) &&
            eq.length === 3 &&
            eq[0] === "Equal" &&
            JSON.stringify(eq[1]) === JSON.stringify([name, source.variable]),
        )?.[2],
  );
  if (ordered.some((v) => v === undefined)) return;
  return ordered.map(translate);
}
export function replaySystem(source, raw, receipt) {
  const values =
    receipt.engine === "checked-cas" ? raw : components(source, raw);
  if (!values) throw Error("Expected explicit component functions");
  return checkLinearSystem(source, values, receipt, raw);
}
// The pinned E74 judge compares the vector returned at 7/10 in component order.
function evaluateAt(f, t) {
  if (f === "t") return t;
  if (typeof f === "number") return f;
  if (!Array.isArray(f)) return NaN;
  const [, a, b] = f,
    l = evaluateAt(a, t);
  switch (f[0]) {
    case "Exp":
      return Math.exp(l);
    case "Negate":
      return -l;
    case "Add":
      return l + evaluateAt(b, t);
    case "Subtract":
      return l - evaluateAt(b, t);
    case "Divide":
      return l / evaluateAt(b, t);
    case "Multiply":
      return l * evaluateAt(b, t);
    case "Power":
      return l ** evaluateAt(b, t);
    default:
      return NaN;
  }
}
export async function evaluateSystem(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  let result;
  if (mode !== "compute-engine") {
    result = await solveLinearSystem(source);
    onAttempt(result.trace.context.received[0]);
  }
  if (
    mode === "compute-engine" ||
    (mode === "kernel-with-fallback" && result.trace.summary.status !== "valid")
  ) {
    if (result) process.send({ intermediate: result });
    const { engine, version } = createEngine(),
      command = engine.box(systemCommand(source)),
      receipt = {
        id: "compute-engine",
        engine: "Compute Engine",
        version,
        representation: "MathJSON",
        command: JSON.stringify(command.json),
        settings: { timeLimit: budgetMs },
      };
    onAttempt(receipt);
    const box = command.evaluate(),
      raw = box.json;
    if (box.has("DSolve") || box.has("Error") || !components(source, raw))
      return { outcome: "unevaluated", benchmarkVerdict: "unsolved", raw };
    result = await replaySystem(source, raw, receipt);
  }
  const t = 0.7,
    evaluated = result.value.map((f) => evaluateAt(f, t)),
    reference = [1 + t + (t * t) / 2, 1 + t, 1].map((y) => y * Math.exp(t));
  const verified = evaluated.every(
    (value, i) =>
      Math.abs(value - reference[i]) <=
      1e-10 + 1e-8 * Math.max(Math.abs(value), Math.abs(reference[i])),
  );
  return {
    outcome: "answer",
    ...result,
    benchmarkVerdict: evaluated.some((x) => !Number.isFinite(x))
      ? "unverified"
      : verified
        ? "verified"
        : "wrong",
    benchmarkEvidence: { at: t, evaluated, reference },
  };
}
