import assert from "node:assert/strict";
import test from "node:test";
import { pendulumPeriod } from "./pendulum-period.mjs";
const source = {
  command: [
    "Integrate",
    ["Divide", 1, ["Sqrt", ["Subtract", ["Cos", "t"], ["Cos", "b"]]]],
    ["Tuple", "t", 0, "b"],
  ],
  domains: { b: "real" },
  premises: [["Greater", "b", 0]],
};
test("finite pendulum period needs an interval below pi and uses the elliptic parameter", () => {
  const general = pendulumPeriod(source);
  assert.equal(general.assess(general.value).status, "proven");
  const [, branch, guard] = general.value;
  assert.equal(general.assess(branch).status, "unchecked");
  assert.equal(
    general.assess(["ConditionalExpression", branch, ["LessEqual", "b", "Pi"]])
      .status,
    "unchecked",
  );
  assert.equal(
    general.assess(["ConditionalExpression", 1, guard]).status,
    "unchecked",
  );
  assert.equal(
    general.assess(["Which", guard, branch, "True", source.command]).status,
    "unchecked",
  );
  const restricted = pendulumPeriod({
    ...source,
    premises: [
      ...source.premises,
      ["Greater", "b", -1],
      general.restriction.guard,
    ],
  });
  assert.equal(restricted.assess(restricted.value).status, "proven");
  assert.deepEqual(restricted.assess(restricted.value).used, [
    "premise-1",
    "premise-3",
  ]);
  const wrong = structuredClone(restricted.value);
  wrong[2][1] = wrong[2][1][1];
  assert.equal(restricted.assess(wrong).status, "unchecked");
  assert.equal(
    pendulumPeriod({ ...source, domains: { b: "complex" } }),
    undefined,
  );
});
test("the convergence query covers the separatrix and larger positive amplitudes", async () => {
  const { checkedRequest } = await import("./factor.ts");
  const query = {
    ...source,
    command: ["FiniteRealIntegralExists", source.command],
    relation: "equivalent",
  };
  const check = (p) => checkedRequest({ ...query, premises: p });
  const threshold = ["Less", "b", "Pi"];
  const general = check(source.premises);
  assert.deepEqual(general.value, threshold);
  assert.equal(general.assess(threshold).status, "proven");
  assert.equal(general.assess("True").status, "unchecked");
  assert.equal(check([]), undefined);
  for (const op of ["Equal", "Greater", "GreaterEqual"]) {
    const result = check([
      ["Greater", "b", 0],
      [op, "b", "Pi"],
    ]);
    assert.equal(result.value, "False");
    assert.deepEqual(result.assess("False").used, ["premise-2"]);
  }
  assert.equal(check([...source.premises, threshold]).value, "True");
  const { checkCoverage, nativeCoverage } = await import(
    "../benchmarks/coverage-probe.mjs"
  );
  const s = nativeCoverage(source);
  const { trace } = await checkCoverage(source, s.value, {
    id: "test",
    version: "1",
    representation: "MathJSON",
    command: "compute",
    engine: "test",
  });
  const cases = trace.steps[0].description.params;
  assert.equal(trace.summary.status, "valid");
  assert.equal(cases.restricted.summary.status, "valid");
  assert.equal(cases.finiteRealIntegral.summary.status, "valid");
  assert.deepEqual(
    JSON.parse(
      cases.finiteRealIntegral.steps[0].proposal.request.input.source.text,
    ),
    query,
  );
});
