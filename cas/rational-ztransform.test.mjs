import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import {
  rationalInverseZTransform,
  rationalZTransform,
} from "./rational-ztransform.ts";

const pow = (a, n) => ["Power", a, n],
  add = (...a) => ["Add", ...a],
  mul = (...a) => ["Multiply", ...a],
  div = (a, b) => ["Divide", a, b],
  sub = (a, b) => ["Subtract", a, b];
const inverse = (X) =>
  rationalInverseZTransform({ command: ["InverseZTransform", X, "z", "n"] });
const forward = (x) =>
  rationalZTransform({ command: ["ZTransform", x, "n", "z"] });

const inputs = {
  "geometric ratio 1/2": div("z", sub("z", div(1, 2))),
  "quarter turn": div("z", add(pow("z", 2), 1)),
  "delay and growth": div(1, sub("z", 2)),
  "ramp": div(pow("z", 2), pow(sub("z", 1), 2)),
  "sixth of a turn": div("z", add(pow("z", 2), ["Negate", "z"], 1)),
  "irrational radius": div("z", add(pow("z", 2), mul(-2, "z"), 2)),
  "cos 0 with irrational radius": div(add("z", 1), add(pow("z", 2), 2)),
  "generic angle": div("z", add(pow("z", 2), "z", 3)),
  "double negative pole": div(
    pow("z", 3),
    mul(sub("z", 1), pow(add("z", div(1, 2)), 2)),
  ),
  "pure delays": add(div(1, pow("z", 2)), 3),
  "repeated complex pair": div("z", pow(add(pow("z", 2), "z", 1), 2)),
};

test("rational inverses are proposed and proven by the exact forward transform", () => {
  for (const [name, X] of Object.entries(inputs)) {
    const study = inverse(X);
    assert.ok(study, name);
    const verdict = study.assess(study.value);
    assert.equal(verdict.status, "proven", name);
    assert.equal(verdict.artifact.convention, "unilateral");
  }
  assert.deepEqual(inverse(inputs["quarter turn"]).value, [
    "Sin",
    ["Multiply", "n", ["Divide", 1, 2], "Pi"],
  ]);
  assert.deepEqual(
    inverse(inputs["irrational radius"]).assess(
      inverse(inputs["irrational radius"]).value,
    ).artifact.region,
    ["Greater", ["Abs", "z"], ["Sqrt", 2]],
  );
});

test("equivalent sequences are accepted and wrong ones are not proven", () => {
  const study = inverse(inputs["quarter turn"]);
  // sin(nπ/2) written with Divide, and as cos((n−1)π/2) is not a supported mode.
  assert.equal(
    study.assess(["Sin", ["Multiply", "n", ["Divide", "Pi", 2]]]).status,
    "proven",
  );
  for (const wrong of [
    ["Cos", ["Multiply", "n", ["Divide", "Pi", 2]]],
    ["Sin", ["Multiply", "n", ["Divide", "Pi", 3]]],
    ["Multiply", 2, ["Sin", ["Multiply", "n", ["Divide", "Pi", 2]]]],
    ["Multiply", ["Power", 2, "n"], ["Sin", ["Multiply", "n", ["Divide", "Pi", 2]]]],
    ["KroneckerDelta", "n", 1],
    ["Sqrt", "n"],
  ])
    assert.notEqual(study.assess(wrong).status, "proven", JSON.stringify(wrong));
  const delayed = inverse(inputs["delay and growth"]);
  assert.equal(
    delayed.assess(["Multiply", ["KroneckerDelta", "n", 0], 0]).status === "proven",
    false,
  );
  // 1/(z−2) = 2^(n−1) for n ≥ 1, i.e. (2^n − δ[n])/2.
  assert.equal(
    delayed.assess(
      add(mul(div(1, 2), pow(2, "n")), mul(div(-1, 2), ["KroneckerDelta", "n", 0])),
    ).status,
    "proven",
  );
});

test("forward transforms state their region of convergence", () => {
  const study = forward(
    add(
      pow(2, "n"),
      mul("n", pow(div(1, 3), "n")),
      ["Cos", mul("n", div("Pi", 3))],
    ),
  );
  assert.equal(study.assess(study.value).status, "proven");
  assert.deepEqual(study.value[2], ["Greater", ["Abs", "z"], 2]);
  // The rational function without its region stays open.
  assert.notEqual(study.assess(study.value[1]).status, "proven");
  assert.notEqual(
    study.assess(["ConditionalExpression", study.value[1], ["Greater", ["Abs", "z"], 1]]).status,
    "proven",
  );
  const shift = forward(["KroneckerDelta", "n", 1]);
  assert.deepEqual(shift.value, [
    "ConditionalExpression",
    ["Divide", 1, "z"],
    ["Greater", ["Abs", "z"], 0],
  ]);
});

test("improper inputs, irrational real ratios and other conventions are not handled", () => {
  assert.equal(inverse(div(pow("z", 2), sub("z", 1))), undefined);
  assert.equal(inverse(div("z", sub(pow("z", 2), 2))), undefined);
  assert.equal(
    rationalInverseZTransform({
      command: ["InverseZTransform", inputs.ramp, "z", "n"],
      convention: "bilateral",
    }),
    undefined,
  );
  assert.equal(forward(pow(["Sqrt", 2], "n")), undefined);
});

test("the dispatcher binds both directions to the same relation and domains", () => {
  const inv = checkedRequest({
    command: ["InverseZTransform", inputs["generic angle"], "z", "n"],
  });
  assert.equal(inv.relation, "has_unilateral_z_transform");
  assert.deepEqual(inv.domains, { n: "integer", z: "complex" });
  assert.equal(inv.assess(inv.value).status, "proven");
  const fw = checkedRequest({
    command: ["ZTransform", pow(div(1, 2), "n"), "n", "z"],
    domains: { n: "integer", z: "complex" },
  });
  assert.equal(fw.relation, "has_unilateral_z_transform");
  assert.equal(fw.assess(fw.value).status, "proven");
});
