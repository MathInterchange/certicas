import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
test("Poisson on a shifted rectangle checks every side and an interior counterexample", () => {
  const u = (x, y) => ["u", x, y],
    p = u("x", "y"),
    eq = (a, b) => ["Equal", a, b];
  const xx = ["D", ["D", p, "x"], "x"],
    yy = ["D", ["D", p, "y"], "y"];
  // u=x²+y so Δu=2 on (2,4)×(−2,1).
  const req = {
    command: null,
    recipe: {
      kind: "solve_pde",
      goal: "unique classical solution",
      dependent: "u",
      variables: ["x", "y"],
      spatialRectangle: [
        [2, 4],
        [-2, 1],
      ],
      equation: eq(["Add", xx, yy], 2),
      boundary: [
        eq(u(2, "y"), ["Add", 4, "y"]),
        eq(u("x", 1), ["Add", ["Square", "x"], 1]),
        eq(u(4, "y"), ["Add", 16, "y"]),
        eq(u("x", -2), ["Subtract", ["Square", "x"], 2]),
      ],
    },
  };
  const s = checkedRequest(req);
  assert.equal(s.assess(s.value).status, "proven");
  assert.deepEqual(s.post(["Add", "y", ["Power", "x", 2]]), [0, 0, 0, 0, 0]);
  const b = s.assess(["Add", s.value, 1]);
  assert.equal(b.artifact.interiorResidual, "proven");
  assert.deepEqual(b.point.x, { numerator: "2", denominator: "1" });
  const w = s.assess(0);
  assert.equal(w.status, "refuted");
  assert.equal(w.artifact.interiorResidual, "refuted");
  const n = (q) => Number(q.numerator) / Number(q.denominator);
  assert.ok(
    n(w.point.x) > 2 &&
      n(w.point.x) < 4 &&
      n(w.point.y) > -2 &&
      n(w.point.y) < 1,
  );
  req.recipe.boundary[0][2] = 100;
  assert.equal(checkedRequest(req), undefined);
});
test("four Dirichlet traces determine a harmonic polynomial with mixed powers", () => {
  const u = (x, y) => ["u", x, y],
    v = u("x", "y"),
    D = (f, x) => ["D", f, x],
    eq = (l, r) => ["Equal", l, r];
  const req = {
    command: null,
    recipe: {
      kind: "solve_pde",
      goal: "unique classical solution",
      dependent: "u",
      variables: ["x", "y"],
      spatialRectangle: [
        [0, 1],
        [0, 2],
      ],
      equation: eq(["Add", D(D(v, "x"), "x"), D(D(v, "y"), "y")], 0),
      boundary: [
        eq(u(0, "y"), 0),
        eq(u(1, "y"), "y"),
        eq(u("x", 0), 0),
        eq(u("x", 2), ["Multiply", 2, "x"]),
      ],
    },
  };
  const s = checkedRequest(req);
  assert.equal(s.assess(["Multiply", "x", "y"]).status, "proven");
  assert.deepEqual(s.post(s.value), [0, 0, 0, 0, 0]);
});
