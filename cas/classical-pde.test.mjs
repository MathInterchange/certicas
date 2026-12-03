import test from "node:test";
import assert from "node:assert/strict";
import { classicalPde } from "./classical-pde.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";

const get = (i) => structuredClone(eRequests.find((j) => j.index === i).source);
const add = (a, b) => ["Add", a, b],
  mul = (a, b) => ["Multiply", a, b],
  d = (a, x) => ["D", a, x],
  eq = (a, b) => ["Equal", a, b];
const exp = (a) => ["Exp", a],
  sin = (a) => ["Sin", a],
  u = (x, y) => ["u", x, y];

test("a characteristic coordinate describes every C1 transport solution on the plane", () => {
  const p = classicalPde(get(75));
  assert.deepEqual(p.value, ["F", add(mul(-2, "x"), "y")]);
  const shifted = ["F", add(5, mul(-3, add("y", mul(-2, "x"))))];
  const proof = p.assess(shifted);
  assert.equal(proof.status, "proven");
  assert.deepEqual(proof.artifact.obligations, {
    regularity: "proven",
    residual: "proven",
    generality: "proven",
    uniqueness: "not claimed",
  });
  assert.deepEqual(p.post(shifted), [0]);
  const wrong = ["F", add("y", mul(2, "x"))],
    bad = p.assess(wrong);
  assert.equal(bad.status, "refuted");
  assert.equal(bad.artifact.witnessProfile, "identity");
  assert.equal(bad.artifact.residualMultiplier, "4");
  assert.deepEqual(p.post(wrong), [mul(8, wrong[1])]);
  assert.deepEqual(bad.point, {
    x: { numerator: "0", denominator: "1" },
    y: { numerator: "0", denominator: "1" },
  });
  const constant = p.assess(["F", 3]);
  assert.equal(constant.status, "unchecked");
  assert.equal(constant.artifact.obligations.residual, "proven");
  assert.equal(constant.artifact.obligations.generality, "unchecked");
  const s = get(75),
    r = s.recipe;
  r.dependent = "v";
  r.variables = ["s", "z"];
  const v = ["v", "s", "z"];
  r.equation = eq(mul(["Divide", 1, 2], d(v, "s")), mul(3, d(v, "z")));
  const other = classicalPde(s);
  assert.equal(other.assess(other.value).status, "proven");
  assert.equal(other.assess(["F", add("z", mul(6, "s"))]).status, "proven");
  r.equation = eq(d(v, "s"), 0);
  assert.equal(classicalPde(s).assess(["F", "z"]).status, "proven");
  r.equation = eq(0, 0);
  assert.equal(classicalPde(s), undefined);
});

test("heat modes check their differential residual, initial coefficient and two endpoints separately", () => {
  const p = classicalPde(get(76)),
    check = p.assess(p.value);
  assert.equal(check.status, "proven");
  assert.ok(
    Object.values(check.artifact.obligations).every((s) => s === "proven"),
  );
  assert.deepEqual(p.post(p.value), [
    0,
    0,
    0,
    mul(exp(mul(-1, "t")), sin("Pi")),
  ]);
  const wrongDecay = mul(exp(mul(-2, "t")), sin("x")),
    bad = p.assess(wrongDecay);
  assert.equal(bad.status, "refuted");
  assert.equal(bad.artifact.obligations.initial, "proven");
  assert.equal(bad.artifact.obligations.residual, "refuted");
  assert.equal(bad.point.t.numerator, "1");
  assert.notEqual(p.post(wrongDecay)[0], 0);
  const wrongProfile = p.assess(mul(3, p.value));
  assert.equal(wrongProfile.status, "refuted");
  assert.equal(wrongProfile.artifact.obligations.residual, "proven");
  assert.equal(wrongProfile.artifact.obligations.initial, "refuted");
  assert.equal(wrongProfile.point.t.numerator, "0");
  const offGrid = p.assess(
    mul(exp(["Divide", mul(-1, "t"), 4]), sin(["Divide", "x", 2])),
  );
  assert.equal(offGrid.artifact.obligations.rightBoundary, "unchecked");
  assert.equal(offGrid.artifact.obligations.leftBoundary, "proven");
  assert.equal(p.assess(["Cos", "x"]).status, "unchecked");
});

test("a different rational diffusivity, interval length, initial time and finite sine series", () => {
  const src = get(76),
    r = src.recipe,
    at = u("x", "t");
  r.equation = eq(mul(3, d(at, "t")), mul(2, d(d(at, "x"), "x")));
  r.spatialInterval = [0, mul(2, "Pi")];
  r.boundary = [eq(u(mul(2, "Pi"), "t"), 0), eq(u(0, "t"), 0)];
  const z = sin(["Divide", "x", 2]),
    w = sin(mul(3, "x"));
  r.initialTime = 3;
  r.initial = [eq(u("x", 3), add(mul(4, z), mul(-2, w)))];
  const p = classicalPde(src);
  assert.equal(p.assess(p.value).status, "proven");
  const dt = ["Subtract", "t", 3];
  const alt = add(
    mul(mul(-2, exp(mul(-6, dt))), w),
    mul(z, mul(exp(["Divide", ["Negate", dt], 6]), 4)),
  );
  assert.equal(p.assess(alt).status, "proven");
  assert.equal(p.post(alt).length, 4);
  const omitted = classicalPde({
    ...src,
    recipe: { ...r, boundary: [r.boundary[0]] },
  });
  assert.equal(omitted, undefined);
  for (const other of [
    { ...r, equation: eq(d(at, "t"), ["Negate", d(d(at, "x"), "x")]) },
    { ...r, initial: [eq(u("x", 3), sin(["Divide", "x", 3]))] },
    { ...r, forcing: "g" },
  ])
    assert.equal(classicalPde({ ...src, recipe: other }), undefined);
});

test("d'Alembert checks the entire real line and both polynomial Cauchy data at a shifted time", () => {
  const at = u("x", "t");
  const source = {
    command: null,
    recipe: {
      kind: "solve_pde",
      variables: ["x", "t"],
      dependent: "u",
      equation: eq(d(d(at, "t"), "t"), mul(4, d(d(at, "x"), "x"))),
      goal: "unique classical solution",
      initialTime: 1,
      initial: { displacement: ["Square", "x"], velocity: "x" },
    },
  };
  const s = classicalPde(source),
    tau = ["Subtract", "t", 1];
  const v = add(["Square", "x"], add(mul("x", tau), mul(4, ["Square", tau])));
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(s.assess(v).status, "proven");
  for (const [delta, row] of [
    [1, 1],
    [tau, 2],
    [["Square", tau], 0],
  ]) {
    const bad = s.assess(add(v, delta));
    assert.equal(bad.status, "refuted");
    assert.ok(bad.artifact.residuals[row].terms.length);
    if (row) assert.equal(bad.point.t.numerator, "1");
  }
  source.recipe.boundary = [];
  assert.equal(classicalPde(source), undefined);
});
