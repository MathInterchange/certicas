import { cosineBoundaryPhase } from "../cas/cosine-boundary.ts";
import { translate } from "../cas/normalize-mathjson.mjs";
export { translate } from "../cas/normalize-mathjson.mjs";
import {
  integrate,
  integrationCommand,
  primitiveResult,
  unresolvedPrimitive,
} from "../cas/integrate.ts";
import { Unsupported } from "../prototypes/guided-integration/expressions.ts";
const x = "x",
  pow = (a, n) => ["Power", a, n],
  exp = (a) => ["Exp", a],
  plus = (a, b) => ["Add", a, b],
  div = (a, b) => ["Divide", a, b],
  mul = (a, b) => ["Multiply", a, b];
const x2 = pow(x, 2);
const integrands = [
  mul(x, exp(x)),
  div(1, plus(x2, 1)),
  pow(["Sin", x], 2),
  mul(x2, ["Ln", x]),
  div(1, plus(pow(x, 3), 1)),
  div(x, pow(plus(x2, 1), 2)),
  div(exp(x), pow(plus(exp(x), 1), 2)),
  div(1, mul(x, ["Ln", x])),
  ["Sqrt", plus(x2, 1)],
  exp(["Negate", x2]),
  mul(pow(x, 3), ["Sin", x]),
  div(1, ["Sqrt", plus(x2, 4)]),
];
export const primitiveJobs = integrands.map((source, i) => ({
  id: "B" + (15 + i),
  family: "B",
  index: 15 + i,
  operation: "integrate",
  source,
}));

function numeric(f, x) {
  if (typeof f === "number") return f;
  if (f === "x") return x;
  if (f === "Pi") return Math.PI;
  if (!Array.isArray(f)) return NaN;
  const [h, a, b] = f.map((node, i) => (i ? numeric(node, x) : node));
  switch (h) {
    case "Add":
      return a + b;
    case "Subtract":
      return a - b;
    case "Multiply":
      return a * b;
    case "Divide":
      return a / b;
    case "Power":
      return a ** b;
    case "Negate":
      return -a;
    case "Exp":
      return Math.exp(a);
    case "Abs":
      return Math.abs(a);
    case "Ln":
      return Math.log(a);
    case "Sqrt":
      return Math.sqrt(a);
    case "Sin":
      return Math.sin(a);
    case "Cos":
      return Math.cos(a);
    case "Erf":
    case "Erfi": {
      // Integrate the exponential series on the bounded B sample interval.
      if (!Number.isFinite(a) || Math.abs(a) > 2) return NaN;
      const ratio = (h === "Erf" ? -1 : 1) * a * a;
      let term = a,
        integral = a;
      for (let k = 1; k <= 40; k++) {
        term *= ratio / k;
        integral += term / (2 * k + 1);
      }
      return (2 * integral) / Math.sqrt(Math.PI);
    }
    case "Arctan":
      return Math.atan(a);
  }
  return NaN;
}
function benchmark(source, evaluate) {
  const h = 1e-5;
  for (const at of [0.31, 0.57, 1.23]) {
    const a = evaluate(at - h),
      b = evaluate(at + h),
      d = (b - a) / (2 * h),
      expected = numeric(source, at);
    if (!Number.isFinite(d) || !Number.isFinite(expected)) return "unverified";
    if (
      Math.abs(d - expected) >
      1e-8 + 1e-6 * Math.max(Math.abs(d), Math.abs(expected))
    )
      return "wrong";
  }
  return "verified";
}
export async function verifyCE(source, raw, receipt, engine, context = {}) {
  try {
    return await primitiveResult(source, translate(raw), raw, receipt, context);
  } catch (e) {
    if (!(e instanceof Unsupported)) throw e;
    const expr = (a) => ({
      latex: engine.box(a).latex,
      source: { syntax: "MathJSON", text: JSON.stringify(a) },
    });
    return unresolvedPrimitive(
      expr(source),
      expr(raw),
      raw,
      receipt,
      e.message,
      context,
    );
  }
}
export async function evaluatePrimitive(request, createEngine, onAttempt) {
  const { source, mode, parameters = [] } = request;
  const context = {
    parameters,
    ...(["F", "H"].includes(request.family) && cosineBoundaryPhase(source)
      ? { cosineBoundary: "upper-phase-limit" }
      : {}),
  };
  let first;
  if (mode !== "compute-engine") {
    const attempt = {
      engine: "checked-cas",
      version: "0.1.0",
      command: integrationCommand(source, parameters, context),
      ...(context.cosineBoundary
        ? { settings: { cosineBoundary: context.cosineBoundary } }
        : {}),
    };
    onAttempt(attempt);
    try {
      const r = await integrate(source, context);
      if (mode === "kernel" || r.trace.summary.status === "valid")
        return {
          outcome: "answer",
          benchmarkVerdict: benchmark(source, (x) => numeric(r.value, x)),
          ...r,
        };
      first = r;
      process.send({ intermediate: r });
    } catch (e) {
      if (!(e instanceof Unsupported)) throw e;
      if (mode === "kernel")
        return {
          outcome: "unsupported",
          benchmarkVerdict: "unavailable",
          reason: e.message,
        };
      process.send({
        intermediate: { attempt, outcome: "unsupported", reason: e.message },
      });
    }
  }
  function selectFallback(second) {
    if (
      first?.trace.summary.status === "incomplete" &&
      (second.outcome !== "answer" ||
        second.trace?.summary.status === "refuted")
    ) {
      process.send({ intermediate: second });
      return {
        ...first,
        outcome: "answer",
        selectedAttempt: 0,
        benchmarkVerdict: benchmark(source, (x) => numeric(first.value, x)),
      };
    }
    return second;
  }
  const { engine, version } = createEngine(),
    command = engine.box(["Integrate", source, "x"]);
  const receipt = {
    id: "compute-engine",
    engine: "Compute Engine",
    version,
    command: JSON.stringify(command.json),
    representation: "MathJSON",
    settings: { timeLimit: request.budgetMs },
  };
  onAttempt(receipt);
  const answer = command.evaluate(),
    raw = answer.json;
  if (answer.has("Integrate") || answer.has("Error"))
    return selectFallback({
      outcome: "unevaluated",
      benchmarkVerdict: "unsolved",
      raw,
    });
  const r = await verifyCE(source, raw, receipt, engine, context);
  const benchmarkVerdict = benchmark(source, (x) => {
    const y = answer.subs({ x }).N();
    return y.im === 0 ? y.re : NaN;
  });
  return selectFallback({ outcome: "answer", benchmarkVerdict, ...r });
}
