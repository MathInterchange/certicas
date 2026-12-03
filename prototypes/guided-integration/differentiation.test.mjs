import test from "node:test";
import assert from "node:assert/strict";
import { realMap } from "./differentiation.ts";
import { parse } from "./notation.ts";
import { checkEqual } from "./check.ts";
import { spawnSync } from "node:child_process";

const axes = ["x", "y"];
const f = (s) => parse(s, axes);
const xy = (...terms) => terms.map(f);

test("the ordinary derivative includes the inner derivative and keeps parameters fixed", () => {
  const g = realMap(["x"], [parse("C*exp(x^2)", "x")]);
  assert.equal(
    g.checkPartial(0, "x", parse("2*x*C*exp(x^2)", "x")).status,
    "proven",
  );
  assert.deepEqual(realMap(["x"], ["C"]).gradient(), [0]);
  const missingParameter = realMap(["x"], [parse("C*x", "x")]).checkPartial(
    0,
    "x",
    0,
  );
  assert.equal(missingParameter.status, "refuted");
  assert.equal(missingParameter.point.C, 1);
});

test("a rectangular Jacobian uses declared coordinate order and compares each cell", () => {
  const g = realMap(["y", "x"], xy("x*y", "sin(x+y)", "y^2"));
  const correct = [xy("x", "y"), xy("cos(x+y)", "cos(x+y)"), xy("2*y", "0")];
  assert.equal(g.checkJacobian(correct).assessment.status, "proven");
  assert.equal(g.checkJacobian(g.jacobian()).entries.length, 6);
  correct[0].reverse();
  const { assessment, entries } = g.checkJacobian(correct);
  assert.equal(assessment.status, "refuted");
  assert.equal(entries[0].coordinate, "y");
  assert.notEqual(assessment.point.x, assessment.point.y);
  assert.throws(() => g.jacobianDeterminant(), /square/);
  assert.throws(() => g.gradient(), /scalar/);
});

test("a gradient and its Hessian include both mixed partials", () => {
  const g = realMap(axes, xy("x^2*y+sin(y)"));
  const expected = [xy("2*y", "2*x"), xy("2*x", "-sin(y)")];
  const h = g.hessian();
  for (let i = 0; i < 2; i++)
    for (let j = 0; j < 2; j++)
      assert.equal(checkEqual(h[i][j], expected[i][j], axes).status, "proven");
  assert.equal(
    g.checkJacobian([xy("2*x*y", "x^2+cos(y)")]).assessment.status,
    "proven",
  );
});

test("directional derivatives evaluate rectangular Jacobians at the point", () => {
  const map = realMap(axes, xy("x*y", "x-y", "C*x"));
  const result = map.directionalDerivative([2, 3], [4, 5]);
  assert.deepEqual(result.slice(0, 2), [22, -1]);
  assert.equal(checkEqual(result[2], f("4*C"), axes).status, "proven");
  assert.deepEqual(map.directionalDerivative([2, 3], [0, 0]), [0, 0, 0]);
  const reversed = realMap(["y", "x"], xy("x*y", "x-y"));
  assert.deepEqual(reversed.directionalDerivative([3, 2], [5, 4]), [22, -1]);
  const singular = realMap(axes, xy("x^2", "y^2"));
  assert.deepEqual(singular.directionalDerivative([0, 1], [1, 0]), [0, 0]);
  assert.throws(() => map.directionalDerivative([2], [4, 5]), /per coordinate/);
  assert.throws(() => map.directionalDerivative([2, 3], [4, 0.5]), /safe integer/);
});

test("signed Jacobian of polar coordinates, orientation reversal and singular maps", () => {
  const vars = ["r", "theta"];
  const map = realMap(
    vars,
    ["r*cos(theta)", "r*sin(theta)"].map((s) => parse(s, vars)),
  );
  assert.equal(
    checkEqual(map.jacobianDeterminant(), "r", vars).status,
    "proven",
  );
  const reversed = realMap([...vars].reverse(), map.outputs);
  assert.equal(
    checkEqual(reversed.jacobianDeterminant(), ["Negate", "r"], vars).status,
    "proven",
  );
  assert.equal(realMap(axes, xy("x", "2*x")).jacobianDeterminant(), 0);
  assert.equal(realMap(["x"], ["x"]).jacobianDeterminant(), 1);
  assert.equal(
    realMap(["x", "y", "z"], ["y", "z", "x"]).jacobianDeterminant(),
    1,
  );
});

test("distinct angles are independent during verification", () => {
  assert.equal(checkEqual(f("sin(x)^2+cos(y)^2"), 1, axes).status, "refuted");
});

test("domain holes, malformed proposals and undeclared coordinates stay visible", () => {
  assert.throws(() => realMap(axes, xy("0*(x/y)")), /nonzero/);
  const g = realMap(axes, xy("x*y"));
  assert.equal(g.checkPartial(0, "x", f("y+0/y")).status, "unchecked");
  assert.equal(g.checkPartial(0, "x", ["Abs", "y"]).status, "unchecked");
  assert.equal(g.checkJacobian([["x"]]).assessment.status, "unchecked");
  const malformed = ["Add", "y"];
  malformed.length = 3;
  assert.equal(g.checkPartial(0, "x", malformed).status, "unchecked");
  assert.throws(() => g.partial(1, "x"), /index/);
  assert.throws(() => g.partial(0, "t"), /coordinate/);
  assert.throws(() => realMap(["x", "x"], [1]));
  assert.throws(() => realMap(["C"], [1]));
  assert.throws(() => realMap(axes, ["z"]));
  assert.equal(parse("theta_1", ["theta_1"]), "theta_1");
});

test("step-by-step differentiation identifies product and nested chain rules", () => {
  const map = realMap(["x"], [parse("x*sin(x^2)", "x")]);
  const step = map.partialSteps(0, "x");
  assert.equal(step.rule, "product");
  assert.deepEqual(step.result, map.partial(0, "x"));
  assert.equal(step.children[0].rule, "variable");
  const sine = step.children[1];
  assert.equal(sine.rule, "sine-chain");
  assert.equal(sine.children[0].rule, "power");
  assert.equal(sine.children[0].children[0].rule, "variable");
  assert.equal(map.checkPartial(0, "x", f("sin(x^2)+2*x^2*cos(x^2)")).status, "proven");
});

test("steps distinguish fixed coordinates and include both quotient operands", () => {
  const map = realMap(axes, xy("x/(1+y^2)"));
  const step = map.partialSteps(0, "y");
  assert.equal(step.rule, "quotient");
  assert.equal(step.children[0].rule, "constant");
  assert.equal(step.children[0].result, 0);
  assert.equal(step.children[1].rule, "sum");
  assert.deepEqual(step.result, map.partial(0, "y"));
  assert.throws(() => map.partialSteps(0, "z"), /coordinate/);
  assert.throws(() => realMap(axes, xy("x/y")), /nonzero/);
});

test("step results follow the supported differentiation rules", () => {
  const examples = [
    ["x-2", "difference", "1"],
    ["-x", "negation", "-1"],
    ["x/(1+x^2)", "quotient", "(1-x^2)/(1+x^2)^2"],
    ["cos(x^2)", "cosine-chain", "-2*x*sin(x^2)"],
    ["exp(x^2)", "exponential-chain", "2*x*exp(x^2)"],
    ["atan(x)", "arctangent-chain", "1/(1+x^2)"],
    ["x^1", "power", "1"],
  ];
  for (const [expression, rule, expected] of examples) {
    const map = realMap(["x"], [parse(expression, "x")]);
    const step = map.partialSteps(0, "x");
    assert.equal(step.rule, rule);
    assert.equal(checkEqual(step.result, parse(expected, "x"), "x").status, "proven");
    assert.equal(map.checkPartialSteps(0, "x", step).assessment.status, "proven");
  }
});

test("a learner's equivalent steps are checked against the requested expression", () => {
  const map = realMap(["x"], [parse("x*x", "x")]);
  const proposal = structuredClone(map.partialSteps(0, "x"));
  proposal.result = parse("x+x", "x");
  assert.deepEqual(map.checkPartialSteps(0, "x", proposal), {
    assessment: { status: "proven", reason: "exact_identity" },
    path: [],
  });
  proposal.expression = parse("x+1", "x");
  assert.equal(map.checkPartialSteps(0, "x", proposal).assessment.status, "refuted");
});

test("an identity outside the checker stays unchecked rather than being accepted", () => {
  const map = realMap(["x"], [parse("sin(2*x)", "x")]);
  const proposal = structuredClone(map.partialSteps(0, "x"));
  proposal.result = parse("2*cos(x+x)", "x");
  assert.equal(map.checkPartialSteps(0, "x", proposal).assessment.status, "unchecked");
});

test("a wrong inner derivative is reported before its consequences", () => {
  const map = realMap(["x"], [parse("x*sin(x^2)", "x")]);
  const proposal = structuredClone(map.partialSteps(0, "x"));
  proposal.children[1].children[0].children[0].result = 0;
  const result = map.checkPartialSteps(0, "x", proposal);
  assert.deepEqual(result.path, [1, 0, 0]);
  assert.equal(result.assessment.status, "refuted");
  assert.equal(result.assessment.reason, "disjoint_exact_enclosures");
});

test("malformed and structurally forged step trees cannot be accepted", () => {
  const map = realMap(axes, xy("x/(1+y^2)"));
  const original = map.partialSteps(0, "y");
  const wrongRule = structuredClone(original);
  wrongRule.rule = "product";
  assert.equal(map.checkPartialSteps(0, "y", wrongRule).assessment.status, "refuted");
  const missing = structuredClone(original);
  missing.children.pop();
  assert.equal(map.checkPartialSteps(0, "y", missing).assessment.status, "refuted");
  const malformed = structuredClone(original);
  malformed.children[1].result = ["Abs", "y"];
  const result = map.checkPartialSteps(0, "y", malformed);
  assert.equal(result.assessment.status, "unchecked");
  assert.deepEqual(result.path, [1]);
  const wrongAxis = structuredClone(original);
  wrongAxis.children[0].variable = "x";
  assert.deepEqual(map.checkPartialSteps(0, "y", wrongAxis).path, [0]);
  assert.throws(() => map.checkPartialSteps(0, "z", original), /coordinate/);
});

test("the derivative command displays nested steps and rejects unsupported domains", () => {
  const cli = new URL("./derivative.mjs", import.meta.url);
  const run = (...args) => spawnSync(process.execPath, [cli.pathname, ...args], { encoding: "utf8" });
  const result = run("x*sin(x^2)");
  assert.equal(result.status, 0);
  assert.match(result.stdout, /\[power\]/);
  assert.match(result.stdout, /\[sine-chain\]/);
  assert.match(result.stdout, /\[product\]/);
  const invalid = run("1/x");
  assert.notEqual(invalid.status, 0);
  assert.match(invalid.stderr, /nonzero/);
});
