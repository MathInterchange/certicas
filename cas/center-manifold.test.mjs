import assert from "node:assert/strict";
import test from "node:test";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
const req = () =>
  structuredClone(eRequests.find((r) => r.index === 101).source);
test("the invariance residual certifies only the normalized finite jet", () => {
  const s = checkedRequest(req()),
    v = s.assess(s.value);
  assert.equal(s.relation, "center_manifold_jet");
  assert.deepEqual(v.artifact.coefficientsFromDegreeTwo, ["-1", "0", "-2"]);
  assert.equal(v.artifact.residualOrderAtLeast, 5);
  assert.equal(
    s.assess(["Negate", ["Square", "x"]]).artifact.firstNonzeroDegree,
    4,
  );
  assert.equal(
    s.assess(["Add", s.value, ["Power", "x", 5]]).status,
    "unchecked",
  );
  assert.equal(
    checkedRequest({ ...req(), relation: "defined_and_equal" }),
    undefined,
  );
});
test("the equations in the submitted solve must represent the jet of the original vector field", () => {
  const s = req();
  const eqs = s.command[2][1][1];
  eqs[2] = eqs[1];
  assert.equal(checkedRequest(s), undefined);
  const t = req();
  t.problem.rhs[1] = [
    "Subtract",
    ["Negate", "y"],
    ["Multiply", 2, ["Square", "x"]],
  ];
  assert.equal(checkedRequest(t), undefined);
  const different = req();
  different.problem.rhs[0] = [
    "Add",
    different.problem.rhs[0],
    ["Power", "x", 6],
  ];
  assert.equal(
    checkedRequest(different).assess(checkedRequest(different).value).status,
    "proven",
  );
});
test("the receipt follows the submitted problem order, including intervening zero coefficients", () => {
  for (const expected of [["-1"], ["-1", "0"], ["-1", "0", "-2", "0", "-12"]]) {
    const n = expected.length + 1,
      source = req();
    source.problem.throughDegree = n;
    const names = expected.map((_, i) => "a" + (i + 2));
    const h = (vars) =>
      vars.length === 1
        ? ["Multiply", vars[0], ["Power", "x", 2]]
        : [
            "Add",
            ...vars.map((v, i) => ["Multiply", v, ["Power", "x", i + 2]]),
          ];
    const H = h(names),
      res = ["Add", ["Multiply", ["D", H, "x"], "x", H], H, ["Square", "x"]];
    const equations = names.map((_, i) => [
      "Equal",
      ["ReplaceAll", ["D", res, ...Array(i + 2).fill("x")], ["Rule", "x", 0]],
      0,
    ]);
    source.command = [
      "Apply",
      ["Function", h(names.map((_, i) => ["At", "w", i + 1])), "w"],
      ["First", ["Solve", ["List", ...equations], ["List", ...names]]],
    ];
    const s = checkedRequest(source),
      a = s.assess(s.value);
    assert.equal(a.status, "proven");
    assert.deepEqual(a.artifact.coefficientsFromDegreeTwo, expected);
    assert.deepEqual(
      a.artifact.residualCoefficientsThroughOrder,
      Array(n + 1).fill("0"),
    );
  }
});
