import test from "node:test";
import assert from "node:assert/strict";
import { integrate, primitiveResult } from "./integrate.ts";

// Evaluate coefficient extraction by Cauchy products of finite polynomials;
// evaluate the remaining sums literally, independently of the proposer.
function evaluate(root, env, cap) {
  const one = [[0, 0, 0], 1],
    axes = ["waveTime", "waveSine", "waveCosine"];
  const product = (a, b) => {
    const terms = new Map();
    for (const [v, c] of a)
      for (const [w, d] of b) {
        const e = v.map((n, i) => n + w[i]),
          k = e.join(",");
        terms.set(k, [e, (terms.get(k)?.[1] ?? 0) + c * d]);
      }
    return [...terms.values()];
  };
  function polynomial(v, scope) {
    if (typeof v === "string" && axes.includes(v))
      return [[axes.map((a) => Number(a === v)), 1]];
    if (typeof v !== "object") return [[one[0], value(v, scope)]];
    if (v[0] === "Coefficient") {
      const [, body, axis, n] = v,
        i = axes.indexOf(axis),
        wanted = value(n, scope);
      return polynomial(body, scope)
        .filter(([e]) => e[i] === wanted)
        .map(([v, c]) => [v.map((d, k) => (k === i ? 0 : d)), c]);
    }
    if (v[0] === "Which")
      return polynomial(value(v[1], scope) ? v[2] : v[4], scope);
    if (v[0] === "Power") {
      const n = value(v[2], scope);
      if (Number.isInteger(n) && n >= 0) {
        let terms = [one];
        const base = polynomial(v[1], scope);
        for (let i = 0; i < n; i++) terms = product(terms, base);
        return terms;
      }
    }
    if (v[0] === "Multiply")
      return product(polynomial(v[1], scope), polynomial(v[2], scope));
    if (v[0] === "Add" || v[0] === "Subtract")
      return [
        ...polynomial(v[1], scope),
        ...polynomial(v[2], scope).map(([e, c]) => [
          e,
          v[0] === "Add" ? c : -c,
        ]),
      ];
    if (v[0] === "Divide")
      return polynomial(v[1], scope).map(([e, c]) => [
        e,
        c / value(v[2], scope),
      ]);
    return [[one[0], value(v, scope)]];
  }
  function value(v, scope) {
    if (typeof v === "number") return v;
    if (typeof v === "string")
      return v === "Pi" ? Math.PI : v === "PositiveInfinity" ? cap : scope[v];
    if (v[0] === "Sum") {
      const [, body, [, index, lo, hi]] = v;
      let s = 0;
      const end = value(hi, scope);
      for (let i = value(lo, scope); i <= end; i++)
        s += value(body, { ...scope, [index]: i });
      return s;
    }
    if (v[0] === "Coefficient")
      return polynomial(v, scope).reduce((a, [, c]) => a + c, 0);
    if (v[0] === "Which") return value(value(v[1], scope) ? v[2] : v[4], scope);
    if (v[0] === "Multiply") {
      const l = value(v[1], scope);
      return l === 0 ? 0 : l * value(v[2], scope);
    }
    const ops = {
      Equal: (a, b) => a === b,
      Greater: (a, b) => a > b,
      Power: (a, b) => a ** b,
      Negate: (a) => -a,
      Divide: (a, b) => a / b,
      Subtract: (a, b) => a - b,
      Add: (a, b) => a + b,
      Abs: Math.abs,
      Sqrt: Math.sqrt,
      Max: Math.max,
      Cos: Math.cos,
      Sin: Math.sin,
      Factorial: (n) => {
        let p = 1;
        for (let i = 1; i <= n; i++) p *= i;
        return p;
      },
      Binomial: (n, k) => {
        let p = 1;
        for (let i = 0; i < k; i++) p *= (n - i) / (i + 1);
        return p;
      },
    };
    return ops[v[0]](...v.slice(1).map((a) => value(a, scope)));
  }
  return value(root, env);
}
test("finite Fourier terms and the anchored sum agree with direct definite integrals", async () => {
  const phase = ["Multiply", "b", "x"],
    L = ["Add", 3, "x"];
  const f = [
    "Multiply",
    ["Multiply", ["Power", L, "m"], ["Cos", phase]],
    ["Power", ["Add", 4, ["Sin", phase]], "n"],
  ];
  const context = { parameters: ["m", "n", "b"], componentAnchor: 0 };
  const { value, trace } = await integrate(f, context);
  assert.equal(trace.summary.status, "valid");
  assert.deepEqual(trace.context.received[0].premises, []);
  assert.deepEqual(trace.summary.used, ["regular-wave-segment"]);
  assert.equal(
    trace.steps[0].proposal.request.relation.kind,
    "derivative_equals_input",
  );
  for (const [m, n, b, x, cap, tolerance] of [
    [2, 2, -1, 0.3, 2, 1e-10],
    [2, 1, 0, -0.2, 2, 1e-10],
    [1, 0, 2, 0.8, 1, 1e-10],
    [0.5, 1, 1, 0.75, 5, 1e-5],
    [1, -1, 1, 0.25, 5, 1e-5],
  ]) {
    const N = 512;
    let integral = 0;
    for (let i = 0; i <= N; i++) {
      const t = (x * i) / N;
      integral +=
        (i === 0 || i === N ? 1 : i % 2 ? 4 : 2) *
        (3 + t) ** m *
        Math.cos(b * t) *
        (4 + Math.sin(b * t)) ** n;
    }
    integral *= x / (3 * N);
    assert.ok(
      Math.abs(evaluate(value, { m, n, b, x }, cap) - integral) < tolerance,
      JSON.stringify({ m, n, b, x, integral }),
    );
  }
  const invalid = ["Negate", value];
  const second = await primitiveResult(
    f,
    invalid,
    invalid,
    trace.context.received[0],
    context,
  );
  assert.equal(second.trace.summary.status, "incomplete");
});
test("a real shifted wave radical has a convergent component primitive", async () => {
  const input = ["Sqrt", ["Add", 4, ["Sin", "x"]]],
    { value, trace } = await integrate(input, { componentAnchor: 0 });
  assert.equal(trace.summary.status, "valid");
  const x = 0.4,
    N = 256;
  let expected = 0;
  for (let i = 0; i <= N; i++)
    expected +=
      (i === 0 || i === N ? 1 : i % 2 ? 4 : 2) *
      Math.sqrt(4 + Math.sin((x * i) / N));
  expected *= x / (3 * N);
  assert.ok(Math.abs(evaluate(value, { x }, 7) - expected) < 1e-8);
});

test("the ordinary wave primitive binds the rational differential system and the terminal branch", async () => {
  const radicand = ["Add", "a", ["Sin", "x"]];
  const f = ["Divide", ["Sqrt", radicand], ["Cos", "x"]];
  const context = { parameters: ["a"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(value[0], "TaylorTransport");
  assert.equal(trace.steps[0].assessment.status, "proven");
  assert.deepEqual(trace.steps[0].assessment.used, ["regular-wave-chart"]);
  assert.deepEqual(trace.context.received[0].premises, []);
  for (const index of [2, 4, 5, 6]) {
    const changed = structuredClone(value);
    changed[index] = 0;
    const result = await primitiveResult(
      f,
      changed,
      changed,
      trace.context.received[0],
      context,
    );
    assert.equal(result.trace.steps[0].assessment.status, "unchecked");
  }
});

test("the upper phase limit is an explicit setting bound to the cosine half power", async () => {
  const phase = ["Add", "c", ["Multiply", "d", "x"]];
  const f = [
    "Divide",
    [
      "Power",
      ["Add", "a", ["Multiply", "a", ["Sec", phase]]],
      ["Divide", 5, 2],
    ],
    ["Power", ["Cos", phase], ["Divide", 3, 2]],
  ];
  const params = { parameters: ["a", "c", "d"] };
  const principal = await integrate(f, params);
  const opted = await integrate(f, {
    ...params,
    cosineBoundary: "upper-phase-limit",
  });
  const step = opted.trace.steps[0];
  assert.deepEqual(opted.trace.context.settings, {
    "checked-cas": { cosineBoundary: "upper-phase-limit" },
  });
  assert.equal(
    opted.trace.context.received[0].settings.cosineBoundary,
    "upper-phase-limit",
  );
  assert.notDeepEqual(opted.value[6], principal.value[6]);
  assert.equal(step.assessment.status, "proven");
  assert.notEqual(
    step.assessment.evidence.binding,
    principal.trace.steps[0].assessment.evidence.binding,
  );
  const wrong = await primitiveResult(
    f,
    opted.value,
    opted.value,
    principal.trace.context.received[0],
    params,
  );
  assert.equal(wrong.trace.steps[0].assessment.status, "unchecked");
  await assert.rejects(integrate("x", { cosineBoundary: "upper-phase-limit" }));
});

test("the emitted positive integer branch moves a symbolic numerator power into the amplitude", async () => {
  const phase = ["Add", "a", ["Multiply", "b", "x"]];
  const power = ["Power", ["Sin", phase], "n"];
  const f = [
    "Multiply",
    ["Multiply", ["Power", ["Add", 1, "x"], "m"], power],
    ["Cos", phase],
  ];
  const context = { parameters: ["a", "b", "m", "n"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(trace.steps[0].assessment.status, "proven");
  assert.ok(
    JSON.stringify(value[4]).includes(
      JSON.stringify(["IfPositiveInteger", "n", power, 1]),
    ),
  );
  const wrong = structuredClone(value);
  wrong[4] = 1;
  assert.equal(
    (await primitiveResult(f, wrong, wrong, trace.context.received[0], context))
      .trace.steps[0].assessment.status,
    "unchecked",
  );
});

test("joined radical constants are bound to the source denominator holes", async () => {
  const phase = ["Add", "a", ["Multiply", "b", "x"]];
  const f = ["Divide", ["Sqrt", ["Add", "a", ["Sin", phase]]], ["Cos", phase]];
  const context = { parameters: ["a", "b"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(value.length, 9);
  assert.ok(JSON.stringify(value[8]).includes(JSON.stringify(["Cos", phase])));
  assert.equal(
    JSON.parse(trace.context.premises[0].expression.source.text)[0],
    "ComponentWaveChart",
  );
  const wrong = structuredClone(value);
  wrong[8] = ["List"];
  assert.equal(
    (await primitiveResult(f, wrong, wrong, trace.context.received[0], context))
      .trace.steps[0].assessment.status,
    "unchecked",
  );
});

test("the public integrator handles a radical of a hyperbolic wave with the original pole guards", async () => {
  const sh = ["Sinh", "x"];
  const f = [
    "Divide",
    ["Add", "A", ["Multiply", "B", sh]],
    ["Power", ["Add", "a", ["Multiply", "b", sh]], ["Divide", 1, 2]],
  ];
  const context = { parameters: ["A", "B", "a", "b"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(value[0], "TaylorTransport");
  assert.equal(trace.steps[0].assessment.status, "proven");
  const wrong = structuredClone(value);
  wrong[5] = 0;
  assert.equal(
    (await primitiveResult(f, wrong, wrong, trace.context.received[0], context))
      .trace.steps[0].assessment.status,
    "unchecked",
  );
});

test("an unweighted symbolic circular power retains its source components", async () => {
  const phase = ["Add", "c", ["Multiply", "d", "x"]];
  const f = ["Power", ["Subtract", -3, ["Multiply", 4, ["Sin", phase]]], "n"];
  const context = { parameters: ["c", "d", "n"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(trace.steps[0].assessment.status, "proven");
  assert.equal(value[0], "TaylorTransport");
  assert.ok(JSON.stringify(value[8]).includes('"IfPositive"'));
  const altered = structuredClone(value);
  altered[8] = ["List"];
  const replay = await primitiveResult(
    f,
    altered,
    altered,
    trace.context.received[0],
    context,
  );
  assert.equal(replay.trace.steps[0].assessment.status, "unchecked");
});
