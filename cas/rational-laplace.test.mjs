import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { rationalInverseLaplace } from "./rational-laplace.ts";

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

test("polynomial parts, irreducible cubics and other conventions are left to other methods", () => {
  assert.equal(inverse(div(pow("s", 2), add(pow("s", 2), 1))), undefined);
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
