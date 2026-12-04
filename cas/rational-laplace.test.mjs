import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import {
  rationalForwardLaplace,
  rationalInverseLaplace,
} from "./rational-laplace.ts";

const pow = (a, n) => ["Power", a, n],
  add = (...a) => ["Add", ...a],
  mul = (...a) => ["Multiply", ...a],
  div = (a, b) => ["Divide", a, b];
const inverse = (F) =>
  rationalInverseLaplace({ command: ["InverseLaplaceTransform", F, "s", "t"] });
const causal = (body) => ["Which", ["Less", "t", 0], 0, "True", body];

const inputs = {
  "distinct real poles": div(1, mul("s", add("s", 1))),
  "triple pole at zero": div(1, pow("s", 3)),
  "irrational frequency": div(1, add(pow("s", 2), 2)),
  "two quadratic factors": div(
    1,
    mul(add(pow("s", 2), 1), add(pow("s", 2), 2)),
  ),
  "repeated real and quadratic poles": div(
    add("s", 3),
    mul(pow(add("s", 1), 2), add(pow("s", 2), 4)),
  ),
  "repeated shifted quadratic": div(1, pow(add(pow("s", 2), mul(2, "s"), 5), 2)),
  "cube of a quadratic": div(1, pow(add(pow("s", 2), 1), 3)),
  "cubic with a quadratic factor": div(1, add(pow("s", 3), 1)),
  "irrational real roots": div("s", add(pow("s", 2), mul(-2, "s"), -1)),
  "mixed multiplicities": div(
    add(pow("s", 3), 2),
    mul(pow(["Subtract", "s", 1], 3), pow(add(pow("s", 2), "s", 1), 2)),
  ),
};

test("general rational inverses are proposed and proven by the exact forward transform", () => {
  for (const [name, F] of Object.entries(inputs)) {
    const study = inverse(F);
    assert.ok(study, name);
    const verdict = study.assess(study.value);
    assert.equal(verdict.status, "proven", name);
    assert.equal(verdict.artifact.convention, "unilateral");
  }
});

test("the checker accepts an equivalent submission and binds the convergence half-plane", () => {
  const study = inverse(inputs["distinct real poles"]);
  const other = causal(["Subtract", 1, ["Exp", ["Negate", "t"]]]);
  const verdict = study.assess(other);
  assert.equal(verdict.status, "proven");
  assert.deepEqual(verdict.artifact.absoluteConvergence, [
    "Greater",
    ["Real", "s"],
    0,
  ]);
  const hyperbolic = inverse(inputs["irrational real roots"]);
  assert.deepEqual(
    hyperbolic.assess(hyperbolic.value).artifact.absoluteConvergence,
    ["Greater", ["Real", "s"], ["Add", 1, ["Sqrt", 2]]],
  );
});

test("wrong coefficients, frequencies, modes or supports are not proven", () => {
  const rejected = (F, mutate) => {
    const study = inverse(F);
    const v = structuredClone(study.value);
    mutate(v);
    assert.notEqual(study.assess(v).status, "proven", JSON.stringify(v));
  };
  // 1/(s²+2) = sin(√2 t)/√2.
  const F = inputs["irrational frequency"];
  rejected(F, (v) => (v[4][1] = ["Divide", 1, 3]));
  rejected(F, (v) => (v[4][3][1][1] = ["Sqrt", 3]));
  rejected(F, (v) => (v[4][3][0] = "Cos"));
  rejected(F, (v) => (v[4][3][0] = "Sinh"));
  rejected(F, (v) => (v[1] = ["Less", "t", 1]));
  const study = inverse(F);
  assert.notEqual(study.assess(study.value[4]).status, "proven");
  assert.notEqual(study.assess(causal(["Sqrt", "t"])).status, "proven");
  rejected(inputs["distinct real poles"], (v) => v[4].pop());
});

test("a polynomial part gives Dirac distributions at 0, checked by the transform s^k", () => {
  const dirac = (k) => ["Dirac", k, 0];
  for (const [F, masses] of [
    [div(pow("s", 2), add(pow("s", 2), 1)), [dirac(0)]],
    [
      div(add(pow("s", 3), 1), add("s", 2)),
      [mul(4, dirac(0)), mul(-2, dirac(1)), dirac(2)],
    ],
    [add(pow("s", 2), mul(3, "s")), [mul(3, dirac(1)), dirac(2)]],
  ]) {
    const study = inverse(F);
    const verdict = study.assess(study.value);
    assert.equal(verdict.status, "proven");
    assert.equal(verdict.artifact.distributions.lowerLimit, "0-");
    assert.equal(verdict.artifact.distributions.osrRule, null);
    const value = study.value[0] === "Add" ? study.value.slice(1) : [study.value];
    assert.deepEqual(value.slice(0, masses.length), masses);
  }
  const pure = inverse(add(pow("s", 2), mul(3, "s")));
  assert.equal(pure.assess(pure.value).artifact.absoluteConvergence, "True");
  // δ − sin t: wrong masses, points or orders are not proven.
  const study = inverse(div(pow("s", 2), add(pow("s", 2), 1)));
  const regular = study.value[2];
  for (const wrong of [
    regular,
    ["Add", mul(2, dirac(0)), regular],
    ["Add", ["Dirac", 0, 1], regular],
    ["Add", dirac(1), regular],
    ["Add", dirac(0), regular, regular],
  ])
    assert.notEqual(study.assess(wrong).status, "proven", JSON.stringify(wrong));
});

test("irreducible cubics and other conventions are left to other methods", () => {
  assert.equal(inverse(div(1, add(pow("s", 3), "s", 1))), undefined);
  assert.equal(
    rationalInverseLaplace({
      command: ["InverseLaplaceTransform", inputs["triple pole at zero"], "s", "t"],
      convention: "bilateral",
    }),
    undefined,
  );
  assert.equal(
    rationalInverseLaplace({
      command: ["InverseLaplaceTransform", inputs["triple pole at zero"], "s", "t"],
      premises: [["Greater", ["Real", "s"], 0]],
    }),
    undefined,
  );
});

test("the dispatcher falls back to the general method with the same relation", () => {
  const study = checkedRequest({
    command: ["InverseLaplaceTransform", inputs["repeated real and quadratic poles"], "s", "t"],
  });
  assert.equal(study.relation, "has_unilateral_laplace_transform");
  assert.equal(study.assess(study.value).status, "proven");
  assert.deepEqual(study.domains, { s: "complex", t: "real" });
});

test("forward transforms of modes and Dirac terms state their half-plane", () => {
  const forward = (f) =>
    rationalForwardLaplace({ command: ["LaplaceTransform", f, "t", "s"] });
  const damped = forward(
    mul(pow("t", 2), ["Exp", ["Negate", "t"]], ["Sin", mul(3, "t")]),
  );
  assert.equal(damped.assess(damped.value).status, "proven");
  assert.deepEqual(damped.value[2], ["Greater", ["Real", "s"], -1]);
  // The same rational function without, or with a wrong, half-plane stays open.
  assert.notEqual(damped.assess(damped.value[1]).status, "proven");
  assert.notEqual(
    damped.assess(["ConditionalExpression", damped.value[1], ["Greater", ["Real", "s"], 0]]).status,
    "proven",
  );
  assert.notEqual(
    damped.assess(["ConditionalExpression", div(1, "s"), damped.value[2]]).status,
    "proven",
  );
  // δ − sin t and its inverse agree; a pure Dirac input converges everywhere.
  const mixed = forward(["Add", ["Dirac", 0, 0], mul(-1, ["Sin", "t"])]);
  assert.equal(mixed.assess(mixed.value).status, "proven");
  assert.equal(mixed.assess(mixed.value).artifact.distributions.lowerLimit, "0-");
  const derivative = forward(mul(3, ["Dirac", 1, 0]));
  assert.deepEqual(derivative.value, ["Multiply", 3, "s"]);
  assert.equal(derivative.assess(derivative.value).artifact.absoluteConvergence, "True");
  const hyperbolic = forward(["Cosh", mul(["Sqrt", 3], "t")]);
  assert.deepEqual(hyperbolic.value[2], ["Greater", ["Real", "s"], ["Sqrt", 3]]);
  // A causal Which form has the same transform; non-modes are left to other methods.
  const causal = forward(["Which", ["Less", "t", 0], 0, "True", ["Exp", "t"]]);
  assert.equal(causal.assess(["ConditionalExpression", div(1, ["Subtract", "s", 1]), ["Greater", ["Real", "s"], 1]]).status, "proven");
  assert.equal(forward(["Sqrt", "t"]), undefined);
  assert.equal(
    rationalForwardLaplace({
      command: ["LaplaceTransform", ["Exp", "t"], "t", "s"],
      premises: [["Greater", ["Real", "s"], 2]],
    }),
    undefined,
  );
});
