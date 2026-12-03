import { test } from "node:test";
import assert from "node:assert/strict";
import { integrate, primitiveResult } from "./integrate.ts";
import { parse } from "../prototypes/guided-integration/notation.ts";
const expr = (s) => parse(s, "x");
test("by-parts recurrence and substitutions certify independently on fresh inputs", async () => {
  for (const s of [
    "x^2*exp(x)",
    "(1-x^3+x^4-x^5+x^6)*exp(x)",
    "(3/2-x^2)*exp(-2*x)",
    "x^2*sin(3*x)",
    "x*cos(-2*x)",
    "cos(x)*x^2",
    "x^4*sin(x)",
    "exp(x)/(1+exp(x))^3",
    "cos(x)/(1+sin(x)^2)",
  ]) {
    const r = await integrate(expr(s));
    assert.equal(r.trace.summary.status, "valid", s);
    assert.equal(r.trace.steps[0].proposal.request.relation.variable, "x");
  }
});
test("equivalent double-angle primitive passes and a lost sign is refuted", async () => {
  const f = expr("sin(x)^2");
  const receipt = {
    id: "student",
    engine: "student",
    command: "submit",
    representation: "MathJSON",
    version: "1",
  };
  const good = expr("x/2-sin(2*x)/4"),
    bad = expr("x/2+sin(2*x)/4");
  assert.equal(
    (await primitiveResult(f, good, good, receipt)).trace.summary.status,
    "valid",
  );
  const wrong = await primitiveResult(f, bad, bad, receipt);
  assert.equal(wrong.trace.summary.status, "refuted");
  assert.equal(wrong.trace.steps[0].assessment.evidence.point.x.numerator, "0");
  assert.deepEqual((await integrate(expr("x/x"))).trace.summary.used, [
    "nonzero-1",
  ]);
});

test("reciprocal certificates bind real logarithm guards and independent constants", async () => {
  const f = ["Divide", 1, "x"],
    { trace, value } = await integrate(f);
  assert.deepEqual(value, [
    "Multiply",
    ["Divide", 1, 2],
    ["Ln", ["Power", "x", 2]],
  ]);
  const step = trace.steps[0],
    evidence = step.assessment.evidence;
  assert.deepEqual(trace.summary.used, ["nonzero-1"]);
  assert.deepEqual(
    evidence.artifact.intervals.map((i) => [i.lower, i.upper, i.constant]),
    [
      ["-infinity", "0", "C1"],
      ["0", "+infinity", "C2"],
    ],
  );
  const verify = async (candidate) =>
    (await primitiveResult(f, candidate, candidate, trace.context.received[0]))
      .trace.steps[0].assessment;
  assert.equal((await verify(["Ln", ["Abs", "x"]])).status, "proven");
  const wrong = await verify(["Ln", "x"]);
  assert.equal(wrong.status, "refuted");
  assert.deepEqual(wrong.evidence.point.x, {
    numerator: "-1",
    denominator: "1",
  });
  assert.equal((await verify(["Negate", value])).status, "refuted");
  assert.equal(
    (await verify(["Ln", ["Abs", ["Subtract", "x", 1]]])).status,
    "refuted",
  );
  assert.equal((await verify(["Sin", "x"])).status, "unchecked");
  assert.equal(
    (await integrate(["Multiply", 1, ["Power", "x", -1]])).trace.summary.status,
    "valid",
  );
  assert.equal(
    (await integrate(["Divide", 3, ["Add", ["Multiply", 2, "x"], 1]])).trace
      .summary.status,
    "valid",
  );
});

test("partial fractions retain rational poles, multiplicities and removable holes", async () => {
  for (const [s, boundaries, logs] of [
    ["1/(x^2-1)", ["-1", "1"], 2],
    ["(2*x+1)/((3*x-2)*(x+1)^2)", ["-1", "2/3"], 2],
    ["(2+3*x)^8/((1-2*x)^3*(3+5*x)^2)", ["-3/5", "1/2"], 2],
    ["1/(x-1)^3", ["1"], 0],
    ["(x^2-1)/(x-1)", ["1"], 0],
  ]) {
    const { trace } = await integrate(expr(s));
    assert.equal(trace.summary.status, "valid", s);
    const proof = trace.steps[0].assessment.evidence.artifact;
    assert.deepEqual(
      proof.intervals.slice(1).map((i) => i.lower),
      boundaries,
    );
    assert.equal(proof.logarithmGuards.length, logs);
    assert.equal(
      new Set(proof.intervals.map((i) => i.constant)).size,
      boundaries.length + 1,
    );
  }
});

test("distinct irrational real poles use exact residues and ordered components", async () => {
  for (const source of ["(-5+2*x)/(-2+3*x^2)", "(3+x)/(1+4*x-x^2)"]) {
    const f = expr(source),
      r = await integrate(f),
      step = r.trace.steps[0];
    assert.equal(step.assessment.status, "proven");
    assert.equal(step.assessment.evidence.artifact.intervals.length, 3);
    const wrong = await primitiveResult(
      f,
      ["Multiply", 2, r.value],
      null,
      r.trace.context.received[0],
    );
    assert.equal(wrong.trace.summary.status, "refuted");
    const shifted = ["Add", r.value, 2];
    assert.equal(
      (await primitiveResult(f, shifted, shifted, r.trace.context.received[0]))
        .trace.summary.status,
      "valid",
    );
  }
});

test("logarithmic substitution checks the original numerator and real domain", async () => {
  const f = expr("(-cos(x)+sin(x))/(cos(x)+sin(x))"),
    { trace, value } = await integrate(f);
  assert.equal(trace.summary.status, "valid");
  assert.deepEqual(trace.summary.used, ["denominator-nonzero"]);
  const receipt = trace.context.received[0];
  const plain = ["Negate", ["Ln", f[2]]];
  const wrong = await primitiveResult(f, plain, plain, receipt);
  assert.equal(wrong.trace.summary.status, "refuted");
  assert.equal(
    wrong.trace.steps[0].assessment.evidence.point.x.numerator,
    "-1",
  );
  assert.equal(
    (await primitiveResult(f, ["Negate", value], null, receipt)).trace.summary
      .status,
    "refuted",
  );
  assert.equal(
    (await integrate(expr("9*exp(x)/(exp(x)+1)"))).trace.summary.used.length,
    0,
  );
});

test("parameterized polynomial primitives hold on every real specialization", async () => {
  const f = parse("(a+b*x)^7*(c+d*x)^7", ["a", "b", "c", "d", "x"]),
    context = { parameters: ["a", "b", "c", "d"] };
  const { value, trace } = await integrate(f, context);
  assert.equal(trace.summary.status, "valid");
  assert.deepEqual(
    trace.context.variables.map((v) => v.name),
    ["x", ...context.parameters],
  );
  const receipt = trace.context.received[0];
  assert.equal(
    (await primitiveResult(f, ["Add", value, "a"], null, receipt, context))
      .trace.summary.status,
    "valid",
  );
  const wrong = await primitiveResult(
    f,
    ["Add", value, ["Multiply", "a", "x"]],
    null,
    receipt,
    context,
  );
  assert.equal(wrong.trace.summary.status, "refuted");
  assert.notEqual(
    wrong.trace.steps[0].assessment.evidence.point.a.numerator,
    "0",
  );
  assert.equal(
    (
      await primitiveResult(
        f,
        ["Divide", ["Multiply", "a", value], "a"],
        null,
        receipt,
        context,
      )
    ).trace.summary.status,
    "incomplete",
  );
  await assert.rejects(integrate(f, { parameters: ["x"] }), RangeError);
});

test("exceptional parameters can refute a generic primitive at a regular point", async () => {
  const f = ["Power", ["Add", "a", ["Multiply", "b", "x"]], "m"];
  const proposed = [
    "Divide",
    ["Power", f[1], ["Add", "m", 1]],
    ["Multiply", "b", ["Add", "m", 1]],
  ];
  const receipt = {
    id: "student",
    engine: "student",
    version: "1",
    command: "submit",
    representation: "MathJSON",
  };
  const r = await primitiveResult(f, proposed, proposed, receipt, {
    parameters: ["a", "b", "m"],
  });
  const e = r.trace.steps[0].assessment.evidence;
  assert.equal(r.trace.summary.status, "refuted");
  assert.equal(e.point.b.numerator, "0");
  assert.equal(e.point.m.numerator, "1");
  assert.equal(e.artifact.integrand, "1");
  const badDomain = ["Divide", 1, ["Subtract", "m", "m"]];
  const u = await primitiveResult(badDomain, proposed, proposed, receipt, {
    parameters: ["m", "a", "b"],
  });
  assert.equal(u.trace.summary.status, "incomplete");
});

test("affine powers partition zero slopes and exceptional exponents before division", async () => {
  const g = ["Add", "a", ["Multiply", "b", "x"]],
    f = ["Power", g, "m"],
    parameters = ["a", "b", "m"];
  const retained = await integrate(f, { parameters });
  assert.equal(retained.trace.summary.status, "valid");
  assert.deepEqual(retained.trace.summary.used, []);
  assert.deepEqual(retained.value[4][4][1], ["Multiply", g, f]);
  assert.deepEqual(
    retained.trace.steps[0].assessment.evidence.artifact.retainedPower,
    f,
  );
  const old = structuredClone(retained.value);
  old[4][4][1] = ["Power", g, ["Add", "m", 1]];
  const full = await primitiveResult(
    f,
    old,
    { value: old },
    retained.trace.context.received[0],
    { parameters },
  );
  assert.equal(full.trace.summary.status, "incomplete");
  assert.equal(
    full.trace.steps[0].assessment.remaining[0].id,
    "real_power_domain_at_nonpositive_base",
  );
  const cases = full.trace.steps[0].description.params;
  for (const sub of [cases.onPositiveBase, cases.withIntegerExponent]) {
    assert.equal(sub.summary.status, "valid");
    assert.deepEqual(sub.context.received, full.trace.context.received);
    assert.deepEqual(
      sub.steps[0].proposal.value,
      full.trace.steps[0].proposal.value,
    );
  }
  assert.notEqual(
    cases.onPositiveBase.steps[0].assessment.evidence.binding,
    cases.withIntegerExponent.steps[0].assessment.evidence.binding,
  );
  assert.deepEqual(cases.unresolved, [
    "And",
    ["LessEqual", g, 0],
    ["Not", ["Element", "m", "Integers"]],
  ]);
  const context = { parameters, positiveBase: g },
    { value, trace } = await integrate(f, context);
  assert.deepEqual(value[1], ["Equal", "b", 0]);
  assert.deepEqual(value[2], ["Multiply", "x", f]);
  assert.deepEqual(trace.summary.used, ["positive-base"]);
  assert.deepEqual(trace.context.received[0].premises, ["positive-base"]);
  const bad = structuredClone(value);
  bad[4][4][2] = "b";
  assert.equal(
    (await primitiveResult(f, bad, bad, trace.context.received[0], context))
      .trace.summary.status,
    "incomplete",
  );
  await assert.rejects(
    integrate(f, { parameters, positiveBase: "x" }),
    /positive-base/,
  );
  assert.equal(
    (
      await integrate(["Power", "x", "m"], {
        parameters: ["m"],
        positiveBase: "x",
      })
    ).trace.summary.status,
    "valid",
  );
});

test("positive irreducible quadratic factors give guarded logarithms and arctangents", async () => {
  for (const s of [
    "1/(x^3+1)",
    "x/(1+x^3)",
    "1/(-1+x^4)",
    "(7+5*x+4*x^2)/(5+4*x+4*x^2)",
    "(x^2-2*x+7)/((x-3)^2*(x^2+2*x+5))",
  ]) {
    const f = expr(s),
      r = await integrate(f);
    assert.equal(r.trace.summary.status, "valid", s);
    const { assessment } = r.trace.steps[0];
    assert(assessment.evidence.artifact.recognized.length);
    const wrong = await primitiveResult(
      f,
      ["Add", r.value, "x"],
      null,
      r.trace.context.received[0],
    );
    assert.equal(wrong.trace.summary.status, "refuted", s);
  }
});

test("a declared integer exponent binds the full real power domain", async () => {
  const base = ["Add", "a", ["Multiply", "b", "x"]],
    f = ["Power", base, "m"];
  const context = { parameters: ["a", "b"], integerParameters: ["m"] };
  const r = await integrate(f, context);
  assert.equal(r.trace.summary.status, "valid");
  assert.equal(
    r.trace.context.variables.find((v) => v.name === "m").membership
      .arguments[1].name,
    "Z",
  );
  assert.deepEqual(r.trace.summary.used, []);
  assert.deepEqual(
    JSON.parse(r.trace.context.received[0].command).integerParameters,
    ["m"],
  );
  const positive = await integrate(f, { ...context, positiveBase: base });
  assert.deepEqual(positive.trace.summary.used, []);
  assert.equal(
    (
      await primitiveResult(f, r.value, r.value, r.trace.context.received[0], {
        parameters: ["a", "b", "m"],
      })
    ).trace.summary.status,
    "incomplete",
  );
  const bad = structuredClone(r.value);
  bad[4][2] = ["Divide", ["Ln", base], "b"];
  assert.equal(
    (await primitiveResult(f, bad, bad, r.trace.context.received[0], context))
      .trace.summary.status,
    "incomplete",
  );
  await assert.rejects(
    integrate(f, { parameters: ["a", "m"], integerParameters: ["m", "b"] }),
    RangeError,
  );
});

test("affine half-powers require a positive denominator and both slope branches", async () => {
  const base = ["Add", "a", ["Multiply", "s", "x"]];
  const context = { parameters: ["a", "s"] };
  const receipt = {
    id: "student",
    engine: "student",
    version: "1",
    command: "submit",
    representation: "MathJSON",
  };
  for (const n of [1, 3, 5, 7]) {
    const f = [
      "Divide",
      ["Add", 7, ["Power", "x", 3]],
      ["Power", base, ["Divide", n, 2]],
    ];
    const { value, trace } = await integrate(f, context);
    assert.equal(trace.summary.status, "valid");
    assert.deepEqual(trace.summary.used, ["positive-base"]);
    assert.deepEqual(trace.context.received[0].premises, []);
    assert.deepEqual(
      JSON.parse(trace.context.premises[0].expression.source.text),
      ["Greater", base, 0],
    );
    const altered = structuredClone(value);
    altered[4][1][2] = ["Add", 1, altered[4][1][2]];
    for (const wrong of [
      altered,
      value[4],
      ["Which", value[1], 0, "True", value[4]],
    ]) {
      const result = await primitiveResult(f, wrong, wrong, receipt, context);
      assert.equal(result.trace.steps[0].assessment.status, "unchecked");
    }
  }
});

test("quadratic trigonometric phases certify curvature of either sign and the degenerate branches", async () => {
  const context = { parameters: ["p", "q"] },
    receipt = {
      id: "reader",
      engine: "reader",
      version: "1",
      command: "submit",
      representation: "MathJSON",
    };
  const phase = [
    "Add",
    ["Multiply", "p", ["Power", "x", 2]],
    ["Add", ["Multiply", "q", "x"], 3],
  ];
  for (const wave of ["Sin", "Cos"]) {
    const input = [wave, phase];
    const { value, trace } = await integrate(input, context);
    assert.equal(trace.summary.status, "valid");
    assert.deepEqual(trace.summary.used, []);
    assert.deepEqual(value[1], ["Equal", "p", 0]);
    assert.deepEqual(value[2][1], ["Equal", "q", 0]);
    for (const corrupt of [
      (v) => (v[4][1][0] = wave === "Sin" ? "Subtract" : "Add"),
      (v) => (v[4][1][2][1][1] = 1),
      (v) => (v[2][2] = 0),
      (v) => {
        for (const arg of [v[4][1][1][1], v[4][1][2][1][2]])
          arg[1] = ["Divide", 0, ["Multiply", 4, "p"]];
      },
    ]) {
      const wrong = structuredClone(value);
      corrupt(wrong);
      assert.equal(
        (await primitiveResult(input, wrong, wrong, receipt, context)).trace
          .summary.status,
        "incomplete",
      );
    }
  }
});

test("weighted quadratic phases differentiate both wave coefficients", async () => {
  const context = { parameters: ["a", "b"] },
    receipt = {
      id: "student",
      engine: "student",
      version: "1",
      command: "submit",
      representation: "MathJSON",
    };
  const phase = [
    "Add",
    ["Multiply", "a", ["Power", "x", 2]],
    ["Multiply", "b", "x"],
  ];
  for (const wave of ["Sin", "Cos"])
    for (const degree of [1, 2, 3]) {
      const f = ["Multiply", ["Add", 5, ["Power", "x", degree]], [wave, phase]];
      const { value, trace } = await integrate(f, context);
      assert.equal(trace.summary.status, "valid");
      for (const corrupt of [
        (v) => (v[4][1][1][1][1] = ["Add", 1, v[4][1][1][1][1]]),
        (v) => (v[4][1][2][2][1] = "x"),
        (v) => (v[2][4][2] = 0),
        (v) => (v[2][2][1] = 0),
      ]) {
        const wrong = structuredClone(value);
        corrupt(wrong);
        assert.equal(
          (await primitiveResult(f, wrong, wrong, receipt, context)).trace
            .summary.status,
          "incomplete",
        );
      }
    }
});

test("the Fresnel square substitution binds its normalization and zero-slope branch", async () => {
  const context = { parameters: ["a", "b"] },
    receipt = {
      id: "test",
      engine: "test",
      version: "1",
      command: "submit",
      representation: "MathJSON",
    };
  const g = ["Add", "a", ["Multiply", "b", "x"]],
    phase = ["Multiply", ["Divide", "Pi", 2], ["Power", g, 2]];
  for (const [trig, special] of [
    ["Cos", "FresnelC"],
    ["Sin", "FresnelS"],
  ]) {
    const f = ["Multiply", [trig, phase], [special, g]],
      { value, trace } = await integrate(f, context);
    assert.equal(trace.summary.status, "valid");
    const generic = await primitiveResult(
      f,
      value[4],
      value[4],
      receipt,
      context,
    );
    assert.equal(generic.trace.steps[0].assessment.status, "refuted");
    assert.equal(
      generic.trace.steps[0].assessment.evidence.point.b.numerator,
      "0",
    );
    const wrong = structuredClone(value);
    wrong[4][2] = ["Multiply", 3, "b"];
    assert.equal(
      (await primitiveResult(f, wrong, wrong, receipt, context)).trace.summary
        .status,
      "incomplete",
    );
    const incorrectPhase = [
      "Multiply",
      [trig, ["Add", phase, 1]],
      [special, g],
    ];
    assert.equal(
      (await primitiveResult(incorrectPhase, value, value, receipt, context))
        .trace.summary.status,
      "incomplete",
    );
  }
});

test("signed Gaussian and hyperbolic reductions preserve degeneracies, sign and scale", async () => {
  const context = { parameters: ["a", "b"] },
    receipt = {
      id: "student",
      engine: "student",
      version: "1",
      command: "submit",
      representation: "MathJSON",
    };
  const q = [
    "Add",
    ["Multiply", "a", ["Power", "x", 2]],
    ["Multiply", "b", "x"],
  ];
  const f = ["Exp", q],
    { value, trace } = await integrate(f, context);
  assert.equal(trace.summary.status, "valid");
  for (const corrupt of [
    (v) => (v[4][1][2][2][0] = "Erf"),
    (v) => (v[4][2][1] = 1),
    (v) => (v[2][2] = 0),
    (v) => (v[4][1][1][2][1][1] = "x"),
  ]) {
    const wrong = structuredClone(value);
    corrupt(wrong);
    assert.equal(
      (await primitiveResult(f, wrong, wrong, receipt, context)).trace.summary
        .status,
      "incomplete",
    );
  }
  for (const h of ["Sinh", "Cosh"]) {
    for (const numerator of [
      [h, q],
      ["Multiply", "x", [h, q]],
      ["Multiply", ["Power", "x", 2], ["Power", [h, q], 2]],
    ])
      assert.equal(
        (await integrate(numerator, context)).trace.summary.status,
        "valid",
      );
    const sq = ["Power", [h, q], 2],
      proposal = (await integrate(sq, context)).value;
    proposal[1][0] = proposal[1][0] === "Add" ? "Subtract" : "Add";
    assert.equal(
      (await primitiveResult(sq, proposal, proposal, receipt, context)).trace
        .summary.status,
      "incomplete",
    );
  }
});

test("a positive logarithm removes the power phase on both real half-lines", async () => {
  const f = ["Cos", ["Ln", "x"]],
    positive = await integrate(f);
  assert.equal(positive.trace.summary.status, "valid");
  assert.deepEqual(positive.trace.summary.used, ["positive-base"]);
  assert.deepEqual(positive.trace.context.received[0].premises, []);
  const phase = [
    "Multiply",
    "b",
    ["Ln", ["Multiply", "c", ["Power", "x", "n"]]],
  ];
  const input = ["Sinh", phase],
    context = { parameters: ["b", "c", "n"] };
  const general = await integrate(input, context);
  assert.equal(general.trace.summary.status, "valid");
  assert.deepEqual(general.trace.summary.used, ["log-positive"]);
  assert.deepEqual(general.trace.context.received[0].premises, []);
  const identity =
    general.trace.steps[0].assessment.evidence.artifact.realLogarithmIdentity;
  assert.deepEqual(identity.on, ["NotEqual", "x", 0]);
  assert.deepEqual(identity.equals, [
    "Add",
    ["Ln", ["Abs", "c"]],
    ["Multiply", "n", ["Ln", ["Abs", "x"]]],
  ]);
  // x=-8, n=1/3 and c=-3 give a positive source argument under real
  // odd-root evaluation. For n=0, an admitted x=0 also has a primitive.
  assert.ok(
    Math.abs(Math.log(-3 * Math.cbrt(-8)) - (Math.log(3) + Math.log(8) / 3)) <
      1e-14,
  );
  const guarded = await integrate(input, { ...context, positiveBase: "x" });
  assert.deepEqual(guarded.trace.summary.used, ["log-positive"]);
  const lost = structuredClone(guarded.value);
  lost[1][1][2] = 0;
  assert.equal(
    (
      await primitiveResult(
        input,
        lost,
        lost,
        guarded.trace.context.received[0],
        { ...context, positiveBase: "x" },
      )
    ).trace.summary.status,
    "incomplete",
  );
  const reciprocal = ["Multiply", phase, ["Power", "x", -1]];
  const int = await integrate(reciprocal, {
    parameters: ["b", "c"],
    integerParameters: ["n"],
  });
  assert.deepEqual(int.trace.summary.used, ["log-positive", "nonzero-x"]);
});

test("power-weighted logarithmic phases bind each base and discharge the resonances", async () => {
  const weight = ["Power", ["Multiply", "e", "x"], "m"];
  const q = [
    "Add",
    "a",
    ["Multiply", "b", ["Ln", ["Multiply", "c", ["Power", "x", "n"]]]],
  ];
  const parameters = ["a", "b", "c", "e", "m", "n"];
  for (const wave of [undefined, "Sin", "Cos", "Sinh", "Cosh"]) {
    const f = ["Multiply", weight, wave ? [wave, q] : q];
    const loose = await integrate(f, { parameters });
    assert.equal(loose.trace.summary.status, "valid");
    assert.deepEqual(loose.trace.summary.used, ["log-positive"]);
    const witness = loose.trace.steps[0].assessment.evidence.artifact;
    assert.deepEqual(witness.weightDilation.left, [
      "Power",
      ["Multiply", "e", ["Multiply", "t", "x"]],
      "m",
    ]);
    assert.deepEqual(witness.weightDilation.right, [
      "Multiply",
      ["Power", "t", "m"],
      weight,
    ]);
    assert.equal(witness.atZero.phaseExponent, 0);
    const one = await integrate(f, { parameters, positiveBase: "x" });
    assert.deepEqual(one.trace.summary.used, ["log-positive"]);
    const positive = { parameters, positiveBases: ["x", weight[1]] };
    const r = await integrate(f, positive);
    assert.deepEqual(r.trace.context.received[0].premises, [
      "positive-base",
      "positive-weight",
    ]);
    assert.equal(r.trace.summary.status, "valid");
    const mixed = await integrate(f, {
      parameters: parameters.filter((n) => n !== "m"),
      integerParameters: ["m"],
      positiveBase: "x",
    });
    assert.equal(mixed.trace.summary.status, "valid");
    const ints = await integrate(f, {
      parameters: parameters.filter((n) => !["m", "n"].includes(n)),
      integerParameters: ["m", "n"],
    });
    assert.deepEqual(ints.trace.summary.used, ["log-positive"]);
    const wrong = structuredClone(r.value);
    if (wave === "Sinh" || wave === "Cosh") wrong[1][1][2] = 0;
    else wrong[2] = 0;
    const result = await primitiveResult(
      f,
      wrong,
      wrong,
      r.trace.context.received[0],
      positive,
    );
    assert.equal(result.trace.summary.status, "incomplete");
    const altered = structuredClone(r.value);
    if (wave === "Sinh" || wave === "Cosh") altered[1][2][4][2] = 1;
    else altered[4][1][2] = 1;
    assert.equal(
      (
        await primitiveResult(
          f,
          altered,
          altered,
          r.trace.context.received[0],
          positive,
        )
      ).trace.summary.status,
      "incomplete",
    );
  }
});

test("the unchanged weight covers a negative cube root and the origin of a constant phase", async () => {
  // Here t is already an input parameter. The positive local chart must
  // bind a different name. Evaluate the original formula with the real
  // cube-root convention at negative bases, and on both sides of zero.
  const w = ["Power", ["Multiply", "t", "x"], "m"];
  const f = ["Multiply", w, ["Ln", ["Multiply", "c", ["Power", "x", "n"]]]];
  const result = await integrate(f, { parameters: ["c", "m", "n", "t"] });
  const dilation =
    result.trace.steps[0].assessment.evidence.artifact.weightDilation;
  assert.equal(dilation.parameter, "tt");
  const third = 1 / 3;
  function evaluate(e, values) {
    if (typeof e === "number") return e;
    if (typeof e === "string") return values[e];
    if (e[0] === "Which")
      return evaluate(e[evaluate(e[1], values) ? 2 : 4], values);
    const [u, v] = e.slice(1).map((arg) => evaluate(arg, values));
    switch (e[0]) {
      case "Equal":
        return u === v;
      case "Multiply":
        return u * v;
      case "Divide":
        return u / v;
      case "Add":
        return u + v;
      case "Subtract":
        return u - v;
      case "Power":
        return v === third ? Math.cbrt(u) : u ** v;
      case "Abs":
        return Math.abs(u);
      case "Ln":
        return Math.log(u);
      default:
        throw Error("Unexpected operator " + e[0]);
    }
  }
  for (const point of [
    { x: -8, t: 1, m: third, n: third, c: -3 },
    { x: -8, t: 0, m: third, n: third, c: -3 },
    { x: -8, t: 0, m: 0, n: third, c: -3 },
    { x: 0, t: 2, m: 0, n: 0, c: 2 },
  ]) {
    const h = 1e-5;
    const derivative =
      (evaluate(result.value, { ...point, x: point.x + h }) -
        evaluate(result.value, { ...point, x: point.x - h })) /
      (2 * h);
    assert.ok(Math.abs(derivative - evaluate(f, point)) < 1e-8);
  }
  for (const sign of [-1, 1]) {
    const x = sign * 1e-15,
      pt = { x, t: 2, m: third, n: 0, c: 2 };
    const quotient =
      (evaluate(result.value, pt) - evaluate(result.value, { ...pt, x: 0 })) /
      x;
    assert.ok(Math.abs(quotient - evaluate(f, { ...pt, x: 0 })) < 1e-5);
  }
});

test("a parametric quadratic reciprocal covers both discriminant signs, double poles and degree drops", async () => {
  const q = [
    "Add",
    ["Add", ["Multiply", "a", ["Power", "x", 2]], ["Multiply", "b", "x"]],
    "c",
  ];
  const f = ["Divide", ["Add", 3, ["Power", "x", 2]], q],
    context = { parameters: ["a", "b", "c"] };
  const { value, trace } = await integrate(f, context);
  assert.deepEqual(trace.summary.used, ["nonzero-denominator"]);
  const evalAt = (e, pt) => {
    if (typeof e === "number") return e;
    if (typeof e === "string") return pt[e];
    if (e[0] === "Which") return evalAt(evalAt(e[1], pt) ? e[2] : e[4], pt);
    const [u, v] = e.slice(1).map((n) => evalAt(n, pt));
    return {
      Equal: () => u === v,
      Power: () => u ** v,
      Add: () => u + v,
      Subtract: () => u - v,
      Multiply: () => u * v,
      Divide: () => u / v,
      Negate: () => -u,
      Abs: () => Math.abs(u),
      Sqrt: () => Math.sqrt(u),
      Ln: () => Math.log(u),
      Arctan: () => Math.atan(u),
    }[e[0]]();
  };
  for (const [a, b, c] of [
    [1, 0, 1],
    [1, 0, -1],
    [1, 2, 1],
    [0, 2, -1],
    [0, 0, 2],
  ]) {
    const x = 0.17,
      h = 1e-6;
    const deriv =
      (evalAt(value, { a, b, c, x: x + h }) -
        evalAt(value, { a, b, c, x: x - h })) /
      (2 * h);
    assert.ok(Math.abs(deriv - evalAt(f, { a, b, c, x })) < 1e-7);
  }
  for (const damage of [
    (t) => (t[4][1][2][1] = ["Add", 1, t[4][1][2][1]]),
    (t) => (t[4][1][2][2][2] = 0),
    (t) => (t[2][4][2] = 0),
    (t) => (t[2][2][1] = 0),
  ]) {
    const bad = structuredClone(value);
    damage(bad);
    const result = await primitiveResult(
      f,
      bad,
      bad,
      trace.context.received[0],
      context,
    );
    assert.equal(result.trace.summary.status, "incomplete");
  }
});

test("exact exponential-log products retain the original log domain", async () => {
  const u = "x";
  const e = ["Exp", u];
  const l = ["Ln", u];
  const f = ["Divide", ["Multiply", e, ["Add", 1, ["Multiply", u, l]]], u];
  const answer = await integrate(f);
  assert.equal(answer.trace.summary.status, "valid");
  assert.deepEqual(answer.trace.summary.used, ["log-positive"]);
  assert.deepEqual(answer.value, ["Multiply", ["Exp", "x"], ["Ln", "x"]]);
  const receipt = answer.trace.context.received[0];
  const bad = ["Multiply", e, ["Multiply", 2, l]];
  assert.notEqual(
    (await primitiveResult(f, bad, { value: bad }, receipt)).trace.summary
      .status,
    "valid",
  );
  const base = expr("2*x+1");
  const shifted = [
    "Divide",
    [
      "Multiply",
      expr("exp(x^2)"),
      [
        "Add",
        expr("2*x"),
        ["Multiply", expr("(2*x+1)*(1+2*x^2)"), ["Ln", base]],
      ],
    ],
    base,
  ];
  const second = await integrate(shifted);
  assert.equal(second.trace.summary.status, "valid");
  assert.deepEqual(
    JSON.parse(second.trace.context.premises[0].expression.source.text),
    ["Greater", expr("2*x+1"), 0],
  );
});

test("monomial reciprocal phases bind the power domain, parity and constant branches", async () => {
  const sinc = ["Divide", ["Sin", "x"], "x"];
  const simple = await integrate(sinc);
  assert.deepEqual(simple.value, ["SinIntegral", "x"]);
  assert.deepEqual(simple.trace.summary.used, ["nonzero-x"]);
  for (const wave of ["Sin", "Cos", "Sinh", "Cosh"]) {
    const phase = ["Add", "c", ["Multiply", "d", ["Power", "x", "n"]]];
    const input = ["Multiply", [wave, phase], ["Power", "x", -1]];
    const ctx = { parameters: ["c", "d", "n"] };
    const original = await integrate(input, ctx);
    assert.equal(original.trace.summary.status, "valid");
    assert.deepEqual(original.trace.summary.used, ["nonzero-x"]);
    const dilation =
      original.trace.steps[0].assessment.evidence.artifact.phaseDilation;
    assert.deepEqual(dilation.xTimesDerivative, ["Multiply", "n", phase[2]]);
    assert.deepEqual(dilation.domain, ["Greater", "t", 0]);
    const guarded = { ...ctx, positiveBase: "x" };
    const receipt = original.trace.context.received[0];
    for (const change of [
      (v) => {
        v[2] = 0;
      },
      (v) => {
        v[4][2] = 0;
      },
      (v) => {
        v[4][4][1][0] = v[4][4][1][0] === "Add" ? "Subtract" : "Add";
      },
      (v) => {
        v[4][4][2] = "d";
      },
    ]) {
      const bad = structuredClone(original.value);
      change(bad);
      const checked = await primitiveResult(
        input,
        bad,
        { value: bad },
        receipt,
        guarded,
      );
      assert.notEqual(checked.trace.summary.status, "valid");
    }
  }
  const fixed = [
    "Divide",
    ["Cosh", ["Add", "a", ["Divide", "b", ["Power", "x", 2]]]],
    "x",
  ];
  assert.equal(
    (await integrate(fixed, { parameters: ["a", "b"] })).trace.summary.status,
    "valid",
  );
});

test("trigonometric substitutions pull back only the reachable pole guards", async () => {
  const sin = ["Sin", "x"],
    cos = ["Cos", "x"];
  const f = [
    "Divide",
    cos,
    ["Multiply", ["Subtract", sin, 1], ["Add", sin, 5]],
  ];
  const r = await integrate(f);
  assert.equal(r.trace.summary.status, "valid");
  assert.deepEqual(
    r.trace.context.premises.map((p) => JSON.parse(p.expression.source.text)),
    [["NotEqual", sin, 1]],
  );
  assert.deepEqual(
    r.trace.steps[0].assessment.evidence.artifact.rangeDischarges,
    ["-5"],
  );
  const scaled = [
    "Divide",
    ["Sin", expr("3*x+1")],
    ["Power", ["Subtract", 1, ["Cos", expr("3*x+1")]], 3],
  ];
  assert.equal((await integrate(scaled)).trace.summary.status, "valid");
  const wrong = await primitiveResult(
    f,
    ["Add", r.value, "x"],
    { value: "extra variable" },
    r.trace.context.received[0],
  );
  assert.equal(wrong.trace.summary.status, "incomplete");
});

test("mixed trigonometric powers verify their circle residual and the stationary branch", async () => {
  const parameters = ["a", "b"],
    context = { parameters };
  const input = parse("(a+sin(a+b*x))^3*cos(a+b*x)^4", ["x", ...parameters]);
  const r = await integrate(input, context);
  assert.equal(r.trace.summary.status, "valid");
  assert.deepEqual(r.value[1], ["Equal", "b", 0]);
  const check = async (candidate) =>
    (
      await primitiveResult(
        input,
        candidate,
        candidate,
        r.trace.context.received[0],
        context,
      )
    ).trace.summary.status;
  for (const change of [
    (v) => {
      v[2] = 0;
    },
    (v) => {
      v[4][2] = "a";
    },
    (v) => {
      v[4][1] = ["Add", v[4][1], ["Sin", ["Add", "a", ["Multiply", "b", "x"]]]];
    },
    (v) => {
      v[4][1] = ["Add", v[4][1], "angleSlot"];
    },
  ]) {
    const wrong = structuredClone(r.value);
    change(wrong);
    assert.notEqual(await check(wrong), "valid");
  }
  const shifted = structuredClone(r.value);
  shifted[4][1] = ["Add", shifted[4][1], ["Power", "a", 2]];
  assert.equal(await check(shifted), "valid");
});

test("tangent and cotangent reduction preserves the original poles", async () => {
  const ctx = { parameters: ["a", "b"] },
    theta = ["Add", "a", ["Multiply", "b", "x"]];
  const tan = ["Tan", theta],
    cot = ["Cot", theta];
  for (const [input, guards] of [
    [["Power", tan, 4], ["cosine-nonzero"]],
    [["Power", cot, 5], ["sine-nonzero"]],
    [
      ["Multiply", tan, cot],
      ["cosine-nonzero", "sine-nonzero"],
    ],
  ]) {
    const r = await integrate(input, ctx);
    assert.equal(r.trace.summary.status, "valid");
    assert.deepEqual(r.trace.summary.used, guards);
    const changed = structuredClone(r.value);
    changed[4][1] = ["Add", changed[4][1], ["Ln", ["Abs", ["Sin", theta]]]];
    const bad = await primitiveResult(
      input,
      changed,
      changed,
      r.trace.context.received[0],
      ctx,
    );
    assert.notEqual(bad.trace.summary.status, "valid");
  }
  const f = ["Power", ["Cot", "x"], 4],
    r = await integrate(f);
  const equivalent = [
    "Add",
    "x",
    ["Subtract", ["Cot", "x"], ["Divide", ["Power", ["Cot", "x"], 3], 3]],
  ];
  assert.equal(
    (
      await primitiveResult(
        f,
        equivalent,
        equivalent,
        r.trace.context.received[0],
      )
    ).trace.summary.status,
    "valid",
  );
});

test("a real log of a square and log absolute value both replay on a tangent component", async () => {
  const f = ["Power", ["Tan", "x"], 3],
    r = await integrate(f);
  assert.equal(r.trace.summary.status, "valid");
  assert.match(JSON.stringify(r.value), /\["Ln",\["Power",\["Cos","x"\],2\]\]/);
  const alt = [
    "Add",
    ["Divide", ["Power", ["Tan", "x"], 2], 2],
    ["Ln", ["Abs", ["Cos", "x"]]],
  ];
  assert.equal(
    (await primitiveResult(f, alt, alt, r.trace.context.received[0])).trace
      .summary.status,
    "valid",
  );
});

test("exponential-integral substitution checks the phase on the original domain", async () => {
  const phase = expr("x+exp(x)"),
    input = expr("(1+exp(x))*exp(x+exp(x))/(x+exp(x))");
  const r = await integrate(input);
  assert.deepEqual(r.value, ["ExpIntegralEi", phase]);
  assert.deepEqual(r.trace.summary.used, ["denominator-nonzero"]);
  const bad = ["ExpIntegralEi", ["Add", phase, 1]];
  assert.notEqual(
    (await primitiveResult(input, bad, bad, r.trace.context.received[0])).trace
      .summary.status,
    "valid",
  );
  const f = expr("(2-x^2)*exp(x/(2+x^2))/(2*x+x^3)");
  assert.equal((await integrate(f)).trace.summary.status, "valid");
});
