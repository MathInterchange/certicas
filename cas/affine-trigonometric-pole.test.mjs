import { test } from "node:test";
import assert from "node:assert/strict";
import { affineTrigPole } from "./affine-trigonometric-pole.ts";
import { integrate } from "./integrate.ts";
const bin = (op, a, b) => [op, a, b],
  mul = (a, b) => bin("Multiply", a, b),
  add = (a, b) => bin("Add", a, b);
function evaluate(f, x) {
  if (typeof f === "number") return f;
  if (f === "x") return x;
  const [h, ...args] = f,
    v = args.map((a) => evaluate(a, x)),
    [a, b] = v;
  return {
    Multiply: () => a * b,
    Add: () => a + b,
    Subtract: () => a - b,
    Divide: () => a / b,
    Power: () => a ** b,
    Negate: () => -a,
    Sin: () => Math.sin(a),
    Cos: () => Math.cos(a),
    Arctan: () => Math.atan(a),
    Ln: () => Math.log(a),
    Sqrt: () => Math.sqrt(a),
  }[h]();
}
test("reciprocal trigonometric charts work across half-angle seams for all three discriminants", () => {
  for (const a of [-7, -5, -3, 0, 3, 5, 7]) {
    const D = add(a, add(mul(3, ["Cos", "x"]), mul(4, ["Sin", "x"])));
    for (const k of [1, 2, 4]) {
      const f = [
        "Divide",
        add(2, add(mul(5, ["Cos", "x"]), mul(-2, ["Sin", "x"]))),
        ["Power", D, k],
      ];
      const p = affineTrigPole(f, []),
        v = p.value(),
        proof = p.assess(v);
      assert.equal(proof.status, "proven");
      assert.equal(proof.used.length, Number(Math.abs(a) <= 5));
      assert.equal(p.assess(add(v, "x")).status, "unchecked");
      for (const at of [-Math.PI, 0, 2.1, Math.PI]) {
        if (Math.abs(evaluate(D, at)) < 0.25) continue;
        const h = 1e-5,
          actual = (evaluate(v, at + h) - evaluate(v, at - h)) / (2 * h),
          expected = evaluate(f, at);
        assert.ok(
          Math.abs(actual - expected) < 1e-6 * (1 + Math.abs(expected)),
          JSON.stringify([a, k, at, actual, expected]),
        );
      }
    }
  }
});
test("zero angular slope and named parameters are bound to the initial request", async () => {
  const angle = add("d", mul("e", "x")),
    D = add(5, mul(3, ["Cos", angle])),
    f = ["Divide", "Unrecognized", D];
  const p = affineTrigPole(f, ["d", "e", "Unrecognized"]),
    v = p.value();
  assert.equal(p.assess(v).status, "proven");
  const bogus = JSON.parse(
    JSON.stringify(v).replaceAll('"Unrecognized"', '"forged"'),
  );
  assert.equal(p.assess(bogus).status, "unchecked");
  const bad = structuredClone(v);
  bad[2] = 0;
  assert.equal(p.assess(bad).status, "unchecked");
  assert.equal(
    (await integrate(f, { parameters: ["d", "e", "Unrecognized"] })).trace
      .summary.status,
    "valid",
  );
});

test("symbolic coefficients keep the zero-amplitude, sign and zero-slope decisions", () => {
  const D = add("a", mul("b", ["Cos", "x"])),
    f = ["Divide", 1, D],
    q = affineTrigPole(f, ["a", "b"]),
    v = q.value();
  assert.equal(q.assess(v).status, "proven");
  const bad = structuredClone(v);
  bad[1][1] = ["Equal", "b", 1];
  assert.equal(q.assess(bad).status, "unchecked");
  function specialize(f, a, b) {
    if (f === "a") return a;
    if (f === "b") return b;
    if (!Array.isArray(f)) return f;
    if (f[0] === "Which") {
      const guard = f[1],
        lhs = evaluate(specialize(guard[1], a, b), 0);
      return specialize(
        f[guard[0] === "Equal" ? (lhs === 0 ? 2 : 4) : lhs > 0 ? 2 : 4],
        a,
        b,
      );
    }
    return [f[0], ...f.slice(1).map((z) => specialize(z, a, b))];
  }
  for (const [a, b] of [
    [5, 3],
    [-5, 3],
    [3, 5],
    [-3, 5],
    [2, 2],
    [2, -2],
    [2, 0],
    [0, 2],
  ]) {
    const g = specialize(v, a, b),
      x = 0.82,
      h = 1e-5;
    assert.ok(
      Math.abs(
        (evaluate(g, x + h) - evaluate(g, x - h)) / (2 * h) -
          1 / (a + b * Math.cos(x)),
      ) < 1e-8,
    );
  }
});
