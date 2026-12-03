import assert from "node:assert/strict";
import { test } from "node:test";
import { affineDenominators } from "./affine-denominators.ts";

const affine = (c, s) => ["Add", c, ["Multiply", s, "x"]];
const base = affine("e", "f"),
  denominator = ["Multiply", affine("a", "b"), affine("c", "d")];
const parameters = ["a", "b", "c", "d", "e", "f", "p"];
const input = ["Multiply", ["Power", base, "p"], ["Power", denominator, -1]];
const group = affineDenominators(input, parameters);

function evaluate(f, env) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return env[f];
  const [head, a, b] = f;
  if (head === "Which") return evaluate(evaluate(a, env) ? b : f[4], env);
  if (head === "Sum") {
    const [, j, lo, hi] = b;
    let r = 0;
    for (let i = evaluate(lo, env); i <= evaluate(hi, env); i++)
      r += evaluate(a, { ...env, [j]: i });
    return r;
  }
  const u = evaluate(a, env),
    v = b === undefined ? undefined : evaluate(b, env);
  switch (head) {
    case "Add":
      return u + v;
    case "Subtract":
      return u - v;
    case "Multiply":
      return u * v;
    case "Divide":
      return u / v;
    case "Negate":
      return -u;
    case "Power":
      return u < 0 && v === 1 / 3 ? Math.cbrt(u) : u ** v;
    case "Re":
      return u;
    case "Element":
      return Number.isInteger(u);
    case "Hypergeometric2F1": {
      const c = evaluate(f[3], env);
      let z = evaluate(f[4], env),
        b = v,
        scale = 1;
      if (Math.abs(z / (z - 1)) < Math.abs(z)) {
        scale = (1 - z) ** -u;
        b = c - b;
        z = z / (z - 1);
      }
      assert.ok(Math.abs(z) < 0.98);
      let term = 1,
        sum = 1;
      for (let j = 1; j <= 2000; j++) {
        term *= (z * (u + j - 1) * (b + j - 1)) / (j * (c + j - 1));
        sum += term;
        if (j > 25 && Math.abs(term) < 1e-16) return scale * sum;
      }
      throw Error("Gauss series did not converge");
    }
    case "Equal":
      return u === v;
    case "GreaterEqual":
      return u >= v;
    case "Ln":
      return Math.log(u);
    case "Abs":
      return Math.abs(u);
    case "Binomial": {
      let n = 1;
      for (let i = 1; i <= v; i++) n = (n * (u - i + 1)) / i;
      return n;
    }
    default:
      throw Error(head);
  }
}

test("affine-pole reduction has a separate certificate for general real exponents", () => {
  const rewritten = group.rewrite();
  assert.equal(group.assessRewrite(rewritten).status, "proven");
  assert.equal(group.assess(group.value()).status, "unchecked");
  const altered = structuredClone(rewritten);
  altered[4][4][4][1][2][1][1] = "d";
  assert.notEqual(group.assessRewrite(altered).status, "proven");
  const env = { a: 1, b: 2, c: 3, d: 4, e: 5, f: 3, p: 0.8, x: 0.271 };
  for (const c of [
    {},
    { b: 0 },
    { d: 0 },
    { a: 2, b: 4, c: 3, d: 6 },
    { b: 0, d: 0 },
  ]) {
    const at = { ...env, ...c };
    assert.ok(Math.abs(evaluate(input, at) - evaluate(rewritten, at)) < 1e-10);
  }
});

test("integer binomial primitives include distinct, coincident and constant factors", () => {
  const F = group.value(),
    proof = group.assess(F, ["p"]);
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.used, [
    "nonzero-denominator",
    "negative-power-domain",
  ]);
  // Distinct centers; proportional factors; a pole at the base origin;
  // one or both denominator slopes zero; constant or negative affine base.
  const standard = { a: 2, b: 1, c: 1, d: 3, e: 1, f: 2 };
  const configurations = [
    {},
    { a: 2, b: 2, c: 3, d: 3 },
    { a: 1, b: 2 },
    { a: 3, b: 0 },
    { c: 4, d: 0 },
    { b: 0, d: 0 },
    { f: 0 },
    { e: -2, f: -1 },
  ];
  for (const c of configurations)
    for (const p of [-4, -1, 0, 1, 4]) {
      const env = { ...standard, ...c, p, x: 0.625 },
        h = 1e-5;
      const derivative =
        (evaluate(F, { ...env, x: env.x + h }) -
          evaluate(F, { ...env, x: env.x - h })) /
        (2 * h);
      const original = evaluate(input, env);
      assert.ok(
        Math.abs(derivative - original) <
          1e-5 * Math.max(1, Math.abs(original)),
        JSON.stringify({ c, p, derivative, original }),
      );
    }
});

test("the integer proof rejects tampered sum bounds, logarithms and substitution signs", () => {
  const F = group.value();
  function replaceFirst(f, head, change) {
    if (!Array.isArray(f)) return false;
    if (f[0] === head) {
      change(f);
      return true;
    }
    return f.slice(1).some((child) => replaceFirst(child, head, change));
  }
  for (const [head, change] of [
    [
      "Limits",
      (v) => {
        v[2] = 1;
      },
    ],
    [
      "Binomial",
      (v) => {
        v[1] = 1;
      },
    ],
    [
      "Ln",
      (v) => {
        v[1] = 1;
      },
    ],
  ]) {
    const v = structuredClone(F);
    assert.equal(replaceFirst(v, head, change), true);
    assert.notEqual(group.assess(v, ["p"]).status, "proven");
  }
  const opposite = structuredClone(F);
  opposite[4][4][1] = "f";
  assert.notEqual(group.assess(opposite, ["p"]).status, "proven");
  const literal = affineDenominators(
    ["Divide", ["Power", base, 2], denominator],
    parameters,
  );
  assert.equal(literal.assess(literal.value()).status, "proven");
  assert.equal(literal.integerPremises.length, 1);
  const capture = affineDenominators(
    ["Divide", ["Power", base, "j"], denominator],
    [...parameters, "j"],
  );
  assert.equal(
    capture.assess(capture.value(), ["j"]).artifact.boundIndex,
    "j_",
  );
});

test("affine-power receipts bind the rewrite and restricted primitive to their own claims", async () => {
  const { affineDenominatorStudy } =
    await import("./affine-denominator-result.ts");
  const { claimBinding } = await import("./trace.ts");
  const study = affineDenominatorStudy(input, parameters),
    candidate = study.value();
  const receipt = {
    id: "proposal",
    engine: "external",
    version: "1",
    representation: "MathJSON",
    command: "externalIntegrate",
    premises: [],
  };
  const r = await study.result(candidate, candidate, receipt);
  assert.deepEqual(r.value.slice(0, 2), [
    "Which",
    ["Element", "p", "Integers"],
  ]);
  assert.match(r.trace.steps[0].proposal.value.latex, /_2F_1/);
  assert.equal(r.trace.summary.status, "valid");
  assert.match(r.trace.steps[0].proposal.value.latex, /\\sum_.*\\binom\{/);

  const { rewrite, integerCase, remaining } =
    r.trace.steps[0].description.params;
  assert.equal(remaining, undefined);
  for (const t of [rewrite, integerCase]) {
    const s = t.steps[0];
    assert.equal(s.assessment.status, "proven");
    assert.equal(
      s.assessment.evidence.binding,
      await claimBinding(t.context, s.receipt, s.proposal),
    );
  }
  assert.equal(
    rewrite.steps[0].proposal.request.relation.kind,
    "defined_and_equal",
  );
  assert.equal(
    integerCase.steps[0].proposal.request.relation.kind,
    "derivative_equals_input",
  );
  assert.equal(
    rewrite.context.variables.find((v) => v.name === "p").membership
      .arguments[1].name,
    "R",
  );
  assert.equal(
    integerCase.context.variables.find((v) => v.name === "p").membership
      .arguments[1].name,
    "Z",
  );
  assert.equal(rewrite.context.received[0].engine, "checked-cas");
  assert.deepEqual(integerCase.context.received[0].premises, []);
  assert.equal(
    JSON.parse(integerCase.context.received[0].native[0].text).sourceEngine,
    "external",
  );
  assert.deepEqual(
    JSON.parse(integerCase.steps[0].proposal.value.source.text),
    candidate[2],
  );
  assert.notEqual(
    integerCase.steps[0].assessment.evidence.binding,
    rewrite.steps[0].assessment.evidence.binding,
  );
  const different = await study.result(42, 42, receipt);
  const malformed = different.trace.steps[0].description.params.integerCase;
  assert.deepEqual(
    JSON.parse(malformed.steps[0].proposal.value.source.text),
    42,
  );
  assert.equal(malformed.summary.status, "incomplete");
  assert.equal(malformed.context.received[0].engine, "external");
  const given = await study.result(
    study.value(["p"]),
    {},
    receipt,
    [["Greater", base, 0]],
    ["p"],
  );
  assert.equal(given.trace.summary.status, "valid");
  assert.deepEqual(given.trace.summary.used, [
    "nonzero-denominator",
    "positive-base",
  ]);
  assert.equal(given.trace.steps[0].description.params.integerCase, undefined);
});

test("a pole logarithm is checked with its actual power and divisor", () => {
  const F = group.value();
  function replaceLog(v, build) {
    if (!Array.isArray(v)) return v;
    if (
      v[0] === "Divide" &&
      v[2] === 2 &&
      v[1]?.[0] === "Ln" &&
      v[1][1]?.[0] === "Power" &&
      v[1][1][2] === 2
    )
      return build(v[1][1][1]);
    return [v[0], ...v.slice(1).map((s) => replaceLog(s, build))];
  }
  assert.ok(JSON.stringify(F).includes('["Divide",["Ln",["Power"'));
  for (const variant of [
    (z) => ["Ln", ["Abs", z]],
    (z) => ["Divide", ["Ln", ["Power", z, 4]], 4],
  ]) {
    assert.equal(group.assess(replaceLog(F, variant), ["p"]).status, "proven");
  }
  for (const variant of [
    (z) => ["Ln", z],
    (z) => ["Divide", ["Ln", ["Power", z, 3]], 3],
    (z) => ["Divide", ["Ln", ["Power", z, 4]], 2],
  ]) {
    assert.equal(
      group.assess(replaceLog(F, variant), ["p"]).status,
      "unchecked",
    );
  }
});

test("noninteger Gauss moments cover both sides of each pole and admitted zeros of the power", () => {
  const branch = group.nonintegerValue();
  const proof = group.assessSplit(group.value(), branch);
  assert.equal(proof.status, "proven");
  const env = { a: 1, b: 2, c: 3, d: 4, e: 0, f: 1, p: 1 / 3, x: 0.25 };
  for (const changes of [
    {},
    { x: -2 },
    { x: -0.65 },
    { x: -0.1 },
    { p: -0.4 },
    { b: 0 },
    { d: 0 },
    { b: 0, d: 0 },
    { a: 0 },
    { c: 0 },
    { a: 0, c: 0 },
    { a: 2, b: 2, c: 4, d: 4, x: -2 },
    { f: 0, e: -2 },
  ]) {
    const pt = { ...env, ...changes },
      h = 1e-6;
    const at = (x, f) => evaluate(f, { ...pt, x });
    const diff = (at(pt.x + h, branch) - at(pt.x - h, branch)) / (2 * h);
    assert.ok(
      Math.abs(diff - at(pt.x, input)) < 1e-6 * (1 + Math.abs(diff)),
      JSON.stringify({ pt, diff, input: at(pt.x, input) }),
    );
  }
  assert.equal(evaluate(branch, { ...env, x: 0 }), 0);
  for (const delta of [-1e-12, 1e-12]) {
    const quotient = evaluate(branch, { ...env, x: delta }) / delta;
    assert.ok(Math.abs(quotient) < 1e-4);
  }
  function changeFirst(f, op, position) {
    if (!Array.isArray(f)) return false;
    if (f[0] === op) {
      f[position] = 77;
      return true;
    }
    return f.slice(1).some((v) => changeFirst(v, op, position));
  }
  for (const [op, index] of [
    ["Hypergeometric2F1", 1],
    ["Hypergeometric2F1", 2],
    ["Hypergeometric2F1", 3],
    ["Hypergeometric2F1", 4],
    ["Re", 1],
  ]) {
    const altered = structuredClone(branch);
    assert.equal(changeFirst(altered, op, index), true);
    assert.equal(group.assessSplit(group.value(), altered).status, "unchecked");
  }
});
