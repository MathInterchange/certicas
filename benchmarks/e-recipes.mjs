import { brusselator, coordinateValues } from "../cas/brusselator.ts";
import { createRequire } from "node:module";
const requireCE = createRequire(
  new URL(
    "../prototypes/polynomial-factorization/package.json",
    import.meta.url,
  ),
);

// Each compiled function evaluates every structurally possible entry of the
// Jacobian. Absent state symbols have identically zero partial derivatives.
// Both build and evaluation tasks compile the entire sparse matrix.
export function evaluateERecipe(source, engine) {
  const recipe = source.recipe;
  if (
    recipe?.kind !== "brusselator_jacobian" ||
    ![10, 50].includes(recipe.cells)
  )
    throw Error("Unknown E workload recipe");
  const { cells, output } = recipe;
  const size = 2 * cells,
    { equations, variables } = brusselator(cells),
    slots = [],
    expressions = [],
    requests = [];
  for (const [row, rhs] of equations.entries()) {
    const symbols = new Set(rhs.flat(Infinity)),
      differentiate = [];
    for (const [column, v] of variables.entries()) {
      if (!symbols.has(v)) continue;
      const command = ["D", rhs, v],
        result = engine.box(command).evaluate();
      if (result.has("D") || result.has("Derivative") || result.has("Error"))
        throw Error("Unresolved symbolic derivative in Jacobian");
      differentiate.push(v);
      slots.push([row, column]);
      expressions.push(result.json);
    }
    requests.push({ rhs, differentiate });
  }
  const { compile } = requireCE("@cortex-js/compute-engine");
  const compilation = compile(engine.box(["List", ...expressions]));
  if (!compilation.success || typeof compilation.run !== "function")
    throw Error("Jacobian compilation failed");
  const command = {
    method: "symbolic differentiation followed by JavaScript compilation",
    requests,
    variables,
    compiled: ["List", ...expressions],
    recipe,
  };
  const evaluate = (k) => {
    const values = compilation.run(coordinateValues(cells, k));
    if (
      !Array.isArray(values) ||
      values.length !== slots.length ||
      !values.every(Number.isFinite)
    )
      throw Error("Invalid compiled Jacobian evaluation");
    return values;
  };
  if (output === "callable") {
    const values = evaluate(7);
    return {
      command,
      raw: {
        kind: "compiled_jacobian_sample",
        pointIndex: 7,
        variables,
        symbolicEntries: slots.map(([i, j], t) => [i, j, expressions[t]]),
        shape: [size, size],
        entries: slots.map(([i, j], t) => [i, j, values[t]]),
      },
    };
  }
  if (output !== "trace sum") throw Error("Unknown Jacobian workload output");
  const diagonal = slots.flatMap(([i, j], k) => (i === j ? [k] : []));
  let total = 0;
  for (let k = 1; k <= 1000; k++) {
    const values = evaluate(k);
    let trace = 0;
    for (const offset of diagonal) trace += values[offset];
    total += trace;
  }
  return { command, raw: total };
}
// Port of the pinned numerical judge for a compiled build or an evaluated trace
// sum. These two checks have no bearing on the symbolic certificate.
export function judgeEJacobian(source, raw) {
  const { cells, output } = source.recipe,
    size = 2 * cells;
  const close = (a, b, tolerance, absolute = 1e-10) =>
    Number.isFinite(a) &&
    Math.abs(a - b) <=
      absolute + tolerance * Math.max(Math.abs(a), Math.abs(b));
  if (output === "trace sum") {
    if (
      Array.isArray(raw) &&
      raw.length === 3 &&
      ["Rational", "Divide"].includes(raw[0]) &&
      Number.isSafeInteger(raw[1]) &&
      Number.isSafeInteger(raw[2]) &&
      raw[2] !== 0
    )
      raw = raw[1] / raw[2];
    if (typeof raw !== "number") return "unverified";
    let total = 0;
    for (let k = 1; k <= 1000; k++) {
      let trace = 0;
      for (let i = 1; i <= cells; i++) {
        const u = 0.1 * i + 0.001 * k,
          v = 0.2 * i + 0.002 * k;
        trace += 2 * u * v - 6;
        trace += -u * u - 2;
      }
      total += trace;
    }
    return close(raw, total, 1e-6, 1e-12) ? "verified" : "wrong";
  }
  if (
    raw?.kind !== "compiled_jacobian_sample" ||
    raw.pointIndex !== 7 ||
    !Array.isArray(raw.entries)
  )
    return "unverified";
  if (raw.shape?.length !== 2 || raw.shape.some((n) => n !== size))
    return "wrong";
  const matrix = Array.from({ length: size }, () => Array(size).fill(0)),
    seen = new Set();
  for (const [i, j, value] of raw.entries) {
    if (
      !Number.isInteger(i) ||
      !Number.isInteger(j) ||
      i < 0 ||
      j < 0 ||
      i >= size ||
      j >= size ||
      seen.has(i * size + j)
    )
      return "wrong";
    seen.add(i * size + j);
    matrix[i][j] = value;
  }
  const expected = Array.from({ length: size }, () => Array(size).fill(0));
  for (let i = 0; i < cells; i++) {
    const u = 0.1 * (i + 1) + 0.007,
      v = 0.2 * (i + 1) + 0.014;
    expected[2 * i][2 * i] = 2 * u * v - 6;
    expected[2 * i][2 * i + 1] = u * u;
    expected[2 * i + 1][2 * i] = 3 - 2 * u * v;
    expected[2 * i + 1][2 * i + 1] = -u * u - 2;
    for (const j of [(i + 1) % cells, (i + cells - 1) % cells]) {
      expected[2 * i][2 * j] += 1;
      expected[2 * i + 1][2 * j + 1] += 1;
    }
  }
  return matrix.every((row, i) =>
    row.every((v, j) => close(v, expected[i][j], 1e-8)),
  )
    ? "verified"
    : "wrong";
}
