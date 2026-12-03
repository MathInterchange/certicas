import { test } from "node:test";
import assert from "node:assert/strict";
import { binomialPowerStudy } from "./binomial-powers.ts";
import { claimBinding } from "./trace.ts";

const parameters = ["a", "b", "c", "d", "e", "f", "g", "m", "n", "p", "q"];
const mul = (a, b) => ["Multiply", a, b];
const add = (a, b) => ["Add", a, b];
const pow = (a, b) => ["Power", a, b];
const bin = (a, b) => add(a, mul(b, pow("x", "n")));
const factors = [
  pow(mul("g", "x"), "m"),
  pow(bin("a", "b"), "p"),
  pow(bin("c", "d"), "q"),
  bin("e", "f"),
];
const input = factors.reduce(mul);
const receipt = {
  id: "kernel",
  engine: "checked-cas",
  version: "0.1.0",
  representation: "MathJSON",
  command: "integrate",
};
const study = binomialPowerStudy(input, parameters);
const value = study.value();
const conditions = (name) => study.cases[name].map((g) => g.condition);

test("two Appell moments bind conditional derivatives to the original binomial product", async () => {
  const { trace } = await study.result(value, { value }, receipt);
  assert.equal(trace.summary.status, "incomplete");
  assert.equal(
    trace.steps[0].assessment.remaining[0].id,
    "real_binomial_power_cases",
  );
  const restricted = trace.steps[0].description.params.restricted;
  assert.equal(restricted.length, 3);
  const digests = [];
  for (const t of restricted) {
    const step = t.steps[0];
    assert.equal(
      step.proposal.request.relation.kind,
      "derivative_equals_input",
    );
    assert.equal(t.summary.status, "valid");
    assert.deepEqual(t.context.received[0].premises, []);
    assert.deepEqual(t.summary.used, [...t.context.premises.map((g) => g.id)]);
    assert.equal(
      step.assessment.evidence.binding,
      await claimBinding(t.context, step.receipt, step.proposal),
    );
    digests.push(step.assessment.evidence.binding);
  }
  assert.equal(new Set(digests).size, 3);
  assert.equal(
    study.assess(
      value,
      conditions("series").filter((f) => f[0] !== "Not"),
    ).status,
    "unchecked",
  );
  assert.equal(
    study.assess(value, conditions("euler").slice(0, -1)).status,
    "unchecked",
  );
  assert.equal(
    study.assess(value, conditions("constant").slice(0, -1)).status,
    "unchecked",
  );
});

test("moment orders, both affine arguments, coefficients and the resonant log must match", () => {
  const regular = value[4];
  const mutators = [
    (v) => (v[4][1] = 1),
    (v) => (v[4][2][1][1] = "f"),
    (v) => (v[4][2][1][2][1][1][2] = 1),
    (v) => (v[4][2][1][2][1][2][1] = 1),
    (v) => (v[4][2][1][2][1][2][2] = "p"),
    (v) => (v[4][2][2][2][1][2][4] = 1),
    (v) => (v[4][2][2][2][1][2][5] = 1),
    (v) => (v[4][2][2][2][1][2][6] = 1),
    (v) => (v[4][2][1][2][2] = 1),
    (v) => (v[1] = ["Equal", "m", 0]),
  ];
  for (const mutate of mutators) {
    const bad = structuredClone(value);
    mutate(bad);
    for (const branch of ["euler", "series"])
      assert.equal(study.assess(bad, conditions(branch)).status, "unchecked");
  }
  const bad = structuredClone(value);
  bad[2][2][2] = 0;
  assert.equal(study.assess(bad, conditions("constant")).status, "unchecked");
  const swapped = structuredClone(value);
  // F1(a;b,b';c;u,v) is symmetric in its two argument/parameter pairs.
  for (const term of swapped[4][2].slice(1)) {
    const F = term[2][1][2];
    [F[2], F[3], F[5], F[6]] = [F[3], F[2], F[6], F[5]];
  }
  [swapped[4][2][1], swapped[4][2][2]] = [swapped[4][2][2], swapped[4][2][1]];
  assert.notDeepEqual(regular, swapped[4]);
  assert.equal(study.assess(swapped, conditions("euler")).status, "proven");
});

test("the signed substitution preserves the unexpanded real bases on their natural domains", () => {
  const s = study.substitution,
    gs = study.substitutionGuards.map((g) => g.condition);
  const proof = study.assessSubstitution(s, gs);
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.artifact.orientation.decreasing, ["Less", "n", 0]);
  assert.equal(study.assessSubstitution(s, [gs[0]]).status, "unchecked");
  assert.equal(
    study.assessSubstitution({ ...s, jacobian: ["Abs", s.jacobian] }, gs)
      .status,
    "unchecked",
  );
  assert.equal(
    study.assessSubstitution({ ...s, transformed: s.transformed[1] }, gs)
      .status,
    "unchecked",
  );
  assert.ok(
    binomialPowerStudy(
      [...mul(factors[3], mul(factors[1], mul(factors[0], factors[2])))],
      parameters,
    ),
  );
  assert.equal(binomialPowerStudy(mul(input, "x"), parameters), undefined);
  const mixed = structuredClone(input);
  mixed[2][2][2][2] = "m";
  assert.equal(binomialPowerStudy(mixed, parameters), undefined);
  const renamed = binomialPowerStudy(input, [...parameters, "t"]);
  assert.notEqual(renamed.substitution.variable, "t");
});

// Independently evaluate the defining double series on interior points.
// This is a numerical regression for the proposal and never a proof receipt.
function evalAt(f, env) {
  if (typeof f !== "object") return typeof f === "number" ? f : env[f];
  if (f[0] === "Which") return evalAt(evalAt(f[1], env) ? f[2] : f[4], env);
  if (f[0] === "Sum") {
    const [, index, lo, hi] = f[2];
    let sum = 0;
    for (let i = evalAt(lo, env); i <= evalAt(hi, env); i++)
      sum += evalAt(f[1], { ...env, [index]: i });
    return sum;
  }
  const a = f.slice(1).map((v) => evalAt(v, env));
  switch (f[0]) {
    case "Power":
      if (a[0] < 0 && Math.abs(a[1]) === 1 / 3)
        return a[1] > 0 ? Math.cbrt(a[0]) : 1 / Math.cbrt(a[0]);
      return a[0] ** a[1];
    case "Element":
      return Number.isInteger(a[0]);
    case "Re":
      return a[0];
    case "GreaterEqual":
      return a[0] >= a[1];
    case "Hypergeometric2F1": {
      let [first, second, c, z] = a,
        scale = 1;
      if (Math.abs(z / (z - 1)) < Math.abs(z)) {
        scale = (1 - z) ** -first;
        second = c - second;
        z = z / (z - 1);
      }
      assert.ok(Math.abs(z) < 0.999);
      let term = 1,
        sum = 1;
      for (let j = 1; j <= 8192; j++) {
        term *= (z * (first + j - 1) * (second + j - 1)) / (j * (c + j - 1));
        sum += term;
        if (j > 25 && Math.abs(term) < 1e-16) return scale * sum;
      }
      throw Error("Truncated Gauss series");
    }
    case "Add":
      return a[0] + a[1];
    case "Subtract":
      return a[0] - a[1];
    case "Binomial": {
      let c = 1;
      for (let j = 1; j <= a[1]; j++) c *= (a[0] + 1 - j) / j;
      return c;
    }
    case "Multiply":
      return a[0] * a[1];
    case "Negate":
      return -a[0];
    case "Divide":
      return a[0] / a[1];
    case "Equal":
      return a[0] === a[1];
    case "Abs":
      return Math.abs(a[0]);
    case "Ln":
      return Math.log(a[0]);
    case "AppellF1": {
      const [s, b, d, c, u, v] = a;
      assert.ok(Math.abs(u) < 0.45 && Math.abs(v) < 0.45);
      const seq = (p, w) => {
        const z = [1];
        for (let i = 1; i <= 70; i++) z.push((z[i - 1] * (p + i - 1) * w) / i);
        return z;
      };
      const left = seq(b, u),
        right = seq(d, v);
      let sum = 0,
        ratio = 1;
      for (let j = 0; j <= 70; j++) {
        let coefficient = 0;
        for (let i = 0; i <= j; i++) coefficient += left[i] * right[j - i];
        sum += ratio * coefficient;
        ratio *= (s + j) / (c + j);
      }
      return sum;
    }
    default:
      throw Error("unexpected operator " + f[0]);
  }
}
test("numerical derivatives of stationary, positive and negative-index moments agree for unseen inputs", () => {
  const fixed = {
      a: 3,
      b: 0.12,
      c: 4,
      d: -0.08,
      e: 0.7,
      f: -0.3,
      g: 1.5,
      p: -1.3,
      q: 0.7,
      x: 0.82,
    },
    h = 0.00001;
  for (const [m, n] of [
    [2.3, 3],
    [-2.5, 3],
    [0.3, -2],
    [-1, 0],
    [2.1, 0],
  ]) {
    const env = { ...fixed, m, n };
    const derivative =
      (evalAt(value, { ...env, x: env.x + h }) -
        evalAt(value, { ...env, x: env.x - h })) /
      (2 * h);
    assert.ok(Math.abs(derivative - evalAt(input, env)) < 2e-8);
  }
});

test("an outer binomial can carry its own exponent without a monomial prefactor", () => {
  const [, p, q, line] = factors;
  for (const outer of [line, add("e", mul("f", pow("x", "r")))]) {
    const input = mul(mul(p, q), outer),
      group = binomialPowerStudy(input, [...parameters, "r"]),
      value = group.value();
    for (const name of ["constant", "euler", "series"]) {
      const guards = group.cases[name].map((g) => g.condition);
      assert.equal(group.assess(value, guards).status, "proven");
      assert.ok(!group.cases[name].some((g) => g.id === "positive-scale"));
    }
    assert.equal(group.assess(value, []).status, "unchecked");
    for (const [n, r] of [
      [2, 1.3],
      [0, -1],
      [0, 3],
    ]) {
      const env = {
          a: 2,
          b: 0.05,
          c: 3,
          d: 0.1,
          e: 4,
          f: 0.2,
          p: 0.4,
          q: -0.3,
          x: 1.2,
          n,
          r,
        },
        h = 0.00001;
      assert.ok(
        Math.abs(
          (evalAt(value, { ...env, x: env.x + h }) -
            evalAt(value, { ...env, x: env.x - h })) /
            (2 * h) -
            evalAt(input, env),
        ) < 1e-7,
      );
    }
    if (outer !== line) {
      for (const [name, id] of [
        ["euler", "positive-second-index"],
        ["series", "nonintegral-second-index"],
      ])
        assert.equal(
          group.assess(
            value,
            group.cases[name]
              .filter((g) => g.id !== id)
              .map((g) => g.condition),
          ).status,
          "unchecked",
        );
      const wrong = structuredClone(value);
      wrong[4][2][2][2] = wrong[4][2][1][2];
      assert.equal(
        group.assess(
          wrong,
          group.cases.euler.map((g) => g.condition),
        ).status,
        "unchecked",
      );
    }
  }
});

test("positive integer exponents give a finite primitive even when both offsets vanish", async () => {
  const { integrate } = await import("./integrate.ts");
  const { SparseRing } = await import("./sparse.ts");
  const { expand, differentiateX } = await import("./polynomial-primitive.ts");
  const { translate } = await import("./normalize-mathjson.mjs");
  const positive = ["n", "p", "q", "m"],
    guards = positive.map((s) => ["Greater", s, 0]);
  const { value: v, trace } = await integrate(input, {
    integerParameters: positive,
    positiveBases: positive,
    parameters: parameters.filter((x) => !positive.includes(x)),
  });
  assert.equal(v[0], "Sum");
  assert.equal(trace.summary.status, "valid");
  assert.deepEqual(
    new Set(trace.context.received[0].premises),
    new Set(trace.summary.used),
  );
  const alternative = (await study.result(value, { value }, receipt)).trace
    .steps[0].description.params.alternativePolynomial;
  assert.equal(alternative.summary.status, "valid");
  assert.equal(alternative.context.received[0].id, "binomial-expansion");
  assert.equal(study.assess(v, guards.slice(1), positive).status, "unchecked");
  assert.equal(study.assess(v, guards, positive.slice(1)).status, "unchecked");
  for (const perturb of [
    (u) => (u[2][3] = "q"),
    (u) => (u[1][1][2][2][2][2] = 7),
    (u) => (u[1][1][1] = 1),
  ]) {
    const bad = structuredClone(v);
    perturb(bad);
    assert.equal(study.assess(bad, guards, positive).status, "unchecked");
  }
  function specialize(v, env) {
    if (typeof v !== "object") return env[v] ?? v;
    if (v[0] === "Which")
      return specialize(specialize(v[1], env) ? v[2] : v[4], env);
    if (v[0] === "Sum") {
      const [, index, lo, hi] = v[2],
        terms = [];
      for (let k = lo; k <= specialize(hi, env); k++)
        terms.push(specialize(v[1], { ...env, [index]: k }));
      return ["Add", ...terms];
    }
    const [a, b] = v.slice(1).map((z) => specialize(z, env));
    if (v[0] === "Equal") return a === b;
    if (v[0] === "Binomial") {
      let c = 1;
      for (let j = 1; j <= b; j++) c = (c * (a + 1 - j)) / j;
      return c;
    }
    if (typeof a === "number" && typeof b === "number") {
      if (v[0] === "Subtract") return a - b;
      if (v[0] === "Add") return a + b;
      if (v[0] === "Multiply") return a * b;
      if (v[0] === "Power") return a ** b;
    }
    return [v[0], a, b];
  }
  const R = new SparseRing(["x"], "lex");
  for (const [a, c, g] of [
    [0, 0, -1],
    [-3, 2, 0],
    [1, -1, 2],
  ]) {
    const env = { a, b: -2, c, d: 1, e: -3, f: 5, g, m: 3, n: 2, p: 3, q: 2 };
    const F = expand(R, translate(specialize(v, env))),
      integrand = expand(R, translate(specialize(input, env)));
    assert.ok(differentiateX(F).equals(integrand));
  }
});

test("the reciprocal-weight resonance includes negative x on the original real domain", async () => {
  const gs = study.resonantGuards.map((g) => g.condition);
  const proof = study.assess(value, gs);
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.used, ["zero-inner-exponent"]);
  const env = {
    x: -2,
    n: 0,
    m: -1,
    a: 1,
    b: 2,
    c: 3,
    d: 4,
    e: 5,
    f: -1,
    g: -2,
    p: 2,
    q: 1,
  };
  const h = 1e-5,
    derivative =
      (evalAt(value, { ...env, x: env.x + h }) -
        evalAt(value, { ...env, x: env.x - h })) /
      (2 * h);
  assert.ok(Math.abs(derivative - evalAt(input, env)) < 1e-7);
  const old = structuredClone(value);
  old[2][2][2][2] = ["Ln", "x"];
  assert.equal(study.assess(old, gs).status, "unchecked");
  assert.equal(study.assess(old, conditions("constant")).status, "unchecked");
  const positive = ["x", "g", add("a", "b"), add("c", "d")].map((base) => [
    "Greater",
    base,
    0,
  ]);
  assert.equal(
    study.assess(old, [...conditions("constant"), ...positive]).status,
    "proven",
  );
  const { trace } = await study.result(value, { value }, receipt);
  assert.equal(
    trace.steps[0].description.params.signedResonance.summary.status,
    "valid",
  );
  assert.equal(trace.summary.status, "incomplete");
});

test("literal binomial orders give exact moments for unrestricted inner and weight powers", async () => {
  const { integrate, primitiveResult } = await import("./integrate.ts");
  const names = parameters.filter((p) => p !== "q" && p !== "p");
  const ctx = { parameters: names };
  const source = [
    factors[0],
    pow(bin("a", "b"), 2),
    pow(bin("c", "d"), 3),
    bin("e", "f"),
  ].reduce(mul);
  const { value: candidate, trace } = await integrate(source, ctx);
  const evidence = trace.steps[0].assessment.evidence.artifact;
  assert.equal(evidence.moments.length, 7);
  assert.deepEqual(trace.summary.used, []);
  for (const point of [
    { x: -2, n: 1 / 3, m: 1 / 3 },
    { x: -2, n: 1, m: -3 }, // the quadratic moment is logarithmic
    { x: 0, n: 1, m: 0 },
    { x: 0, n: 0, m: 0 },
    { x: -2, n: 0, m: -1 },
    { x: 1, n: -1, m: 2, a: 0, c: 0, g: 0 },
  ]) {
    const env = {
      a: 1,
      b: 0.21,
      c: 0.5,
      d: -0.39,
      e: 0.25,
      f: -0.52,
      g: 1.75,
      ...point,
    };
    const h = 1e-5,
      at = (x, f) => evalAt(f, { ...env, x });
    const diff =
      (at(env.x + h, candidate) - at(env.x - h, candidate)) / (2 * h);
    assert.ok(Math.abs(diff - at(env.x, source)) < 1e-7, JSON.stringify(point));
  }
  for (const damage of [
    (v) => (v[2][1] = 0),
    (v) => (v[2][2][1][1] = 0),
    (v) => (v[2][2][2] = 0),
    (v) => (v[2][2][4][2] = 0),
    (v) => (v[2] = v[1]),
  ]) {
    const bad = structuredClone(candidate);
    damage(bad);
    const replay = await primitiveResult(source, bad, bad, receipt, ctx);
    assert.equal(replay.trace.steps[0].assessment.status, "unchecked");
  }
  const swapped = ["Add", candidate[2], candidate[1]];
  assert.equal(
    (await primitiveResult(source, swapped, swapped, receipt, ctx)).trace
      .summary.status,
    "valid",
  );
});

test("the finite alternative restricts only the two binomial orders and includes zero orders", async () => {
  const { integrate } = await import("./integrate.ts");
  const original = await study.result(value, { value }, receipt);
  const restricted =
    original.trace.steps[0].description.params.alternativePolynomial;
  assert.equal(original.trace.summary.status, "incomplete");
  assert.deepEqual(
    restricted.context.premises.map((p) =>
      JSON.parse(p.expression.source.text),
    ),
    [
      ["GreaterEqual", "p", 0],
      ["GreaterEqual", "q", 0],
    ],
  );
  assert.deepEqual(
    restricted.context.variables
      .filter((v) => v.membership.arguments[1].name === "Z")
      .map((v) => v.name),
    ["p", "q"],
  );
  assert.deepEqual(
    restricted.context.received[0].premises,
    restricted.summary.used,
  );
  const formula = JSON.parse(restricted.steps[0].proposal.value.source.text);
  const constraints = [
    ["GreaterEqual", "p", 0],
    ["GreaterEqual", "q", 0],
  ];
  assert.equal(study.assess(formula, constraints, ["p", "q"]).status, "proven");
  assert.equal(study.assess(formula, constraints, ["p"]).status, "unchecked");
  assert.equal(
    study.assess(formula, constraints.slice(1), ["p", "q"]).status,
    "unchecked",
  );
  const explicit = await integrate(input, {
    integerParameters: ["p", "q"],
    positiveBases: ["p", "q"],
    parameters: parameters.filter((s) => s !== "p" && s !== "q"),
  });
  assert.equal(explicit.trace.summary.status, "valid");
  assert.deepEqual(explicit.value, formula);
  for (const sample of [
    { x: -2, n: 1 / 3, m: 1 / 3, p: 2, q: 0 },
    { x: -2, n: 1, m: -3, p: 2, q: 3 },
    { x: -2, n: 0, m: -1, p: 0, q: 0 },
    { x: 0, n: 1, m: 0, p: 0, q: 3 },
    { x: 1, n: -2, m: 0, p: 3, q: 1 },
  ]) {
    const env = {
        a: 0,
        b: 0.23,
        c: 0,
        d: 0.16,
        e: 0.37,
        f: 0.24,
        g: 1.75,
        ...sample,
      },
      h = 1e-5;
    const at = (x, f) => evalAt(f, { ...env, x });
    const diff = (at(env.x + h, formula) - at(env.x - h, formula)) / (2 * h);
    assert.ok(Math.abs(diff - at(env.x, input)) < 1e-7, JSON.stringify(sample));
  }
  for (const damage of [
    (v) => (v[1][1][2][1][2][1] = ["Equal", 0, 0]),
    (v) => (v[1][1][2][2][2][4][1] = 1),
    (v) => (v[1][1][2][1][2][2] = 0),
  ]) {
    const altered = structuredClone(formula);
    damage(altered);
    assert.equal(
      study.assess(altered, constraints, ["p", "q"]).status,
      "unchecked",
    );
  }
});

test("a single binomial pole leaves one reciprocal moment under a nonnegative order", async () => {
  const { integrate, primitiveResult } = await import("./integrate.ts");
  const orderNames = ["a", "b", "c", "d", "e", "f", "n", "p"];
  const f = [
    pow(bin("a", "b"), "p"),
    bin("e", "f"),
    pow(bin("c", "d"), -1),
  ].reduce(mul);
  const study = binomialPowerStudy(f, orderNames);
  const previous = study.value();
  const general = await study.result(previous, { value: previous }, receipt);
  const proof = general.trace.steps[0].description.params.alternativePolynomial;
  assert.equal(general.trace.summary.status, "incomplete");
  assert.equal(proof.summary.status, "valid");
  assert.deepEqual(
    proof.context.variables
      .filter((v) => v.membership.arguments[1].name === "Z")
      .map((v) => v.name),
    ["p"],
  );
  assert.deepEqual(
    proof.context.premises.map((p) => JSON.parse(p.expression.source.text)),
    [["GreaterEqual", "p", 0]],
  );
  assert.deepEqual(proof.summary.used, proof.context.received[0].premises);
  const s = proof.steps[0];
  assert.equal(
    s.assessment.evidence.binding,
    await claimBinding(proof.context, s.receipt, s.proposal),
  );
  const candidate = JSON.parse(s.proposal.value.source.text);
  assert.notDeepEqual(candidate, general.value);
  const gs = [["GreaterEqual", "p", 0]];
  assert.equal(study.assess(candidate, gs, []).status, "unchecked");
  assert.equal(study.assess(candidate, [], ["p"]).status, "unchecked");
  const ctx = {
    parameters: orderNames.filter((x) => x !== "p"),
    integerParameters: ["p"],
    positiveBases: ["p"],
  };
  const direct = await integrate(f, ctx);
  assert.deepEqual(direct.value, candidate);
  assert.equal(direct.trace.summary.status, "valid");
  assert.deepEqual(
    direct.trace.context.received[0].premises,
    direct.trace.summary.used,
  );
  assert.equal(
    (
      await primitiveResult(f, candidate, candidate, receipt, {
        parameters: orderNames,
      })
    ).trace.summary.status,
    "incomplete",
  );
  for (const sample of [
    { x: 0, n: 1 },
    { x: 0, n: 2 },
    { x: 0, n: 0, d: 0 },
    { x: -2, n: 1 / 3 },
    { x: -2, n: -1 },
    { x: -2, n: -1 / 3, d: 0.25 },
    { x: -2, n: 2 },
    { x: 2, n: 1.5, c: -1, d: 1 },
    { x: -2, n: 2, c: 0, d: 1 },
    { x: 1.5, n: 1, c: 0, d: 1 },
    { x: 2, n: 0.5, c: 0.4, d: 0 },
    { x: 2, n: -1, c: 0.3, d: 0 }, // polynomial moment 1/x
    { x: 2, n: 1.5, p: 0, a: 0, b: 0 },
  ]) {
    const pt = {
        a: 0.4,
        b: 0.3,
        c: 1,
        d: 0.7,
        e: 0.2,
        f: -0.9,
        p: 2,
        ...sample,
      },
      h = 1e-5;
    const at = (x, expr) => evalAt(expr, { ...pt, x });
    const diff = (at(pt.x + h, candidate) - at(pt.x - h, candidate)) / (2 * h);
    assert.ok(
      Math.abs(diff - at(pt.x, f)) < 2e-6 * (1 + Math.abs(diff)),
      JSON.stringify({ pt, diff, source: at(pt.x, f) }),
    );
  }
  function mutate(v, head, index, x) {
    if (!Array.isArray(v)) return false;
    if (v[0] === head) {
      v[index] = x;
      return true;
    }
    return v.slice(1).some((f) => mutate(f, head, index, x));
  }
  for (const [head, index, target] of [
    ["Hypergeometric2F1", 2, 4],
    ["Hypergeometric2F1", 4, 1],
    ["Limits", 2, 1],
    ["Binomial", 2, 3],
    ["Element", 1, "n"],
    ["Re", 1, 1],
  ]) {
    const alt = structuredClone(candidate);
    assert.ok(mutate(alt, head, index, target));
    assert.equal(study.assess(alt, gs, ["p"]).status, "unchecked");
  }
});

test("stationary binomials keep signed bases and the original domain with a single premise", () => {
  assert.deepEqual(conditions("constant"), [["Equal", "n", 0]]);
  for (const [x, g, m] of [
    [-2, -3, 0.5],
    [-2, 3, 3],
    [2, 0, 2],
    [0, 2, 2],
    [-2, 3, -1],
  ]) {
    const env = {
      x,
      g,
      m,
      n: 0,
      p: 2,
      q: 3,
      a: -5,
      b: 2,
      c: -2,
      d: 1,
      e: 1,
      f: 2,
    };
    const h = 1e-5,
      at = (v) => evalAt(value, { ...env, x: v });
    assert.ok(
      Math.abs((at(x + h) - at(x - h)) / (2 * h) - evalAt(input, env)) < 1e-5,
    );
  }
  assert.equal(study.assess(value, []).status, "unchecked");
});
test("an independent outer order keeps its signed logarithm when both powered binomials are stationary", () => {
  const outer = binomialPowerStudy(
    mul(mul(factors[1], factors[2]), add("e", mul("f", pow("x", "r")))),
    [...parameters, "r"],
  );
  const F = outer.value(),
    proof = outer.assess(F, [["Equal", "n", 0]]);
  assert.deepEqual(proof.used, ["zero-inner-exponent"]);
  for (const r of [-1, 2, -2]) {
    const env = {
      x: -1.5,
      a: -3,
      b: 1,
      c: 1,
      d: 2,
      e: -1,
      f: 1,
      p: 2,
      q: 1,
      n: 0,
      r,
    };
    const h = 1e-5,
      at = (x) => evalAt(F, { ...env, x });
    assert.ok(
      Math.abs(
        (at(env.x + h) - at(env.x - h)) / (2 * h) - 12 * (-1 + env.x ** r),
      ) < 1e-7,
    );
  }
});
test("two vanishing coefficients certify independent signed monomials even when n is nonzero", async () => {
  const conditions = [
      ["Equal", "b", 0],
      ["Equal", "d", 0],
    ],
    F = study.value([], conditions);
  assert.deepEqual(study.assess(F, conditions).used, [
    "first-coefficient-zero",
    "second-coefficient-zero",
  ]);
  assert.equal(study.assess(F, conditions.slice(1)).status, "unchecked");
  const damaged = structuredClone(F);
  damaged[2][2][2][4][2] = 1;
  assert.equal(study.assess(damaged, conditions).status, "unchecked");
  const general = await study.result(value, { value }, receipt);
  const restricted =
    general.trace.steps[0].description.params.constantCoefficients;
  assert.equal(restricted.summary.status, "valid");
  assert.deepEqual(
    restricted.context.received[0].premises,
    restricted.summary.used,
  );
  for (const [x, m, n] of [
    [-2, -1, 3],
    [-1.3, 1, -2],
    [2, 0.5, 1.5],
    [0, 2, 3],
  ]) {
    const env = {
        x,
        m,
        n,
        a: -2,
        b: 0,
        c: 3,
        d: 0,
        p: 2,
        q: -1,
        e: 2,
        f: 3,
        g: 2,
      },
      h = 1e-5;
    const at = (z) => evalAt(F, { ...env, x: z });
    assert.ok(
      Math.abs((at(x + h) - at(x - h)) / (2 * h) - evalAt(input, env)) < 1e-6,
    );
  }
});

test("independent anchored moments continue past each pole and keep the two half-lines distinct", async () => {
  const { integrate, primitiveResult } = await import("./integrate.ts");
  const env = {
    g: 1,
    m: 1,
    n: 2,
    a: 1,
    b: -1,
    p: -1,
    c: 1,
    d: 0,
    q: 1,
    e: 1,
    f: 0,
  };
  function at(v, vars) {
    if (typeof v === "number") return v;
    if (typeof v === "string") return vars[v];
    const op = v[0],
      args = v.slice(1);
    if (op === "Which") return at(at(args[0], vars) ? args[1] : args[3], vars);
    if (op === "Function")
      return (...values) =>
        at(args[0], {
          ...vars,
          ...Object.fromEntries(args.slice(1).map((a, i) => [a, values[i]])),
        });
    if (op === "Apply")
      return at(args[0], vars)(...args.slice(1).map((v) => at(v, vars)));
    if (op === "Element") return Number.isFinite(at(args[0], vars));
    const vs = args.map((a) => at(a, vars));
    if (op === "List") return vs;
    if (op === "LauricellaFD") {
      assert.equal(vs[0], 1);
      assert.equal(vs[2], 2);
      // Composite Simpson quadrature independently evaluates the standard Euler integral.
      const count = 512;
      let sum = 0;
      for (let i = 0; i <= count; i++)
        sum +=
          (i === 0 || i === count ? 1 : i % 2 ? 4 : 2) *
          vs[3].reduce(
            (prod, u, j) => prod * (1 - (u * i) / count) ** -vs[1][j],
            1,
          );
      return sum / (3 * count);
    }
    const ops = {
      Min: Math.min,
      Max: Math.max,
      Abs: Math.abs,
      Subtract: (a, b) => a - b,
      Equal: (a, b) => a === b,
      Greater: (a, b) => a > b,
      Or: (a, b) => a || b,
      Add: (a, b) => a + b,
      Multiply: (a, b) => a * b,
      Divide: (a, b) => a / b,
      Power: (a, b) => a ** b,
      Negate: (a) => -a,
      Ln: Math.log,
    };
    return ops[op](...vs);
  }
  const anchor = "h",
    ctx = { parameters: [...parameters, anchor], componentAnchor: anchor };
  const res = await integrate(input, ctx);
  assert.equal(res.trace.summary.status, "valid");
  assert.match(res.trace.steps[0].proposal.value.latex, /F_D/);
  const guards = res.trace.context.premises.map((g) =>
    JSON.parse(g.expression.source.text),
  );
  assert.deepEqual(
    guards.map((g) => g[0]),
    ["Exists"],
  );
  const quantifier = guards[0][2],
    point = quantifier[1][1];
  assert.equal(quantifier[0], "ForAll");
  assert.deepEqual(quantifier[2], [
    "RealDefined",
    JSON.parse(JSON.stringify(input).replaceAll('"x"', JSON.stringify(point))),
  ]);
  function onComponent(h, x) {
    const box = quantifier[1][2],
      margin = guards[0][1][1],
      vars = { h, x, [margin]: 0 };
    const [l, r] = box.slice(1).map((v) => at(v, vars));
    return [-1, 1].every((pole) => pole < l || pole > r);
  }
  for (const [h, x] of [
    [2, 3],
    [-2, -3],
    [0.25, 0.5],
    [-0.25, -0.5],
    [-0.25, 0.5],
    [0, 0.5],
    [0.5, 0],
  ]) {
    const vars = { ...env, h, x };
    assert.ok(onComponent(h, x));
    const expected = -Math.log(Math.abs((1 - x * x) / (1 - h * h))) / 2;
    assert.ok(Math.abs(at(res.value, vars) - expected) < 1e-8);
    assert.ok(at(res.value, { ...vars, x: h }) === 0);
  }
  for (const [h, x] of [
    [2, 0.5],
    [-2, -0.5],
    [1, 1.2],
    [2, -3],
  ])
    assert.ok(!onComponent(h, x));
  // Noncontiguous moments have different indices. Resonance k=0 has no 1/k pole.
  for (const vars of [
    { ...env, m: -1, n: 2, b: 0, h: 2, x: 3 },
    { ...env, m: -1, n: 0, b: 0, h: -2, x: -3 },
  ]) {
    assert.ok(Math.abs(at(res.value, vars) - Math.log(1.5)) < 1e-8);
  }
  // Both base roots are admitted here. The exact primitive for
  // x (1-x²)(4-x²) is 2x²-5x⁴/4+x⁶/6 on the entire real line.
  const poly = (x) => 2 * x * x - (5 * x ** 4) / 4 + x ** 6 / 6;
  for (const [h, x] of [
    [-3, 3],
    [-1.2, 2.4],
    [2, 1],
    [-1, 0],
    [0, 2.5],
  ]) {
    const actual = at(res.value, { ...env, p: 1, q: 1, c: 4, d: -1, h, x });
    assert.ok(Math.abs(actual - poly(x) + poly(h)) < 1e-8);
  }
  const bad = ["Negate", res.value];
  const rejected = await primitiveResult(
    input,
    bad,
    { value: bad },
    receipt,
    ctx,
  );
  assert.equal(rejected.trace.summary.status, "incomplete");
});

test("an unguarded request emits the bound component primitive and declares its complex sector", async () => {
  const { integrate, primitiveResult } = await import("./integrate.ts");
  const answer = await integrate(input, { parameters });
  const step = answer.trace.steps[0];
  assert.equal(step.assessment.status, "proven");
  assert.deepEqual(step.assessment.used, ["real-interior-or-principal-sector"]);
  const scope = JSON.parse(
    answer.trace.context.premises[0].expression.source.text,
  );
  assert.deepEqual(scope[1], answer.value[1]);
  assert.equal(
    answer.trace.context.variables.find((v) => v.name === "x").membership
      .arguments[1].name,
    "C",
  );
  assert.equal(
    step.assessment.evidence.binding,
    await claimBinding(answer.trace.context, step.receipt, step.proposal),
  );
  const other = structuredClone(answer.value);
  other[2] = 0;
  const replay = await primitiveResult(input, other, other, receipt, {
    parameters,
  });
  assert.equal(replay.trace.steps[0].assessment.status, "unchecked");
});
