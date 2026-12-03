import test from "node:test";
import assert from "node:assert/strict";
import { gaussianWave } from "./gaussian-wave.ts";
import { formalChain, doubleAngleRadical } from "./chain-products.ts";
import { regularAlgebraicChart } from "./regular-charts.ts";
import { mobiusLogLadder } from "./mobius-log-ladder.ts";

test("the Gaussian coefficient split binds the poles and the half-angle", () => {
  const phase = ["Add", "c", ["Multiply", "d", "x"]];
  const f = [
    "Divide",
    ["Sec", phase],
    ["Add", "ImaginaryUnit", ["Cot", phase]],
  ];
  const q = gaussianWave(f, ["c", "d"]);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.equal(q.assess(0).status, "unchecked");
  f[2][2][1] = "x";
  assert.equal(gaussianWave(f, ["c", "d"]), undefined);
});
test("formal product rule rejects a changed jet and a repeated scalar factor", () => {
  const f = ["f", "x"],
    u = ["FormalDerivativeAt", 1, f],
    d = ["Add", "a", ["Multiply", "b", ["Power", f, 2]]];
  const q = formalChain(["Divide", u, d], ["a", "b"]);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.equal(
    formalChain(["Divide", ["FormalDerivativeAt", 2, f], d], ["a", "b"]),
    undefined,
  );
  assert.equal(
    formalChain(
      ["Divide", u, ["Add", "a", ["Multiply", "b", d[2]]]],
      ["a", "b"],
    ),
    undefined,
  );
});
test("the rational double-angle chart requires the exact second frequency", () => {
  const make = (k) => [
    "Multiply",
    ["Power", ["Sin", "x"], 3],
    ["Power", ["Sin", ["Multiply", k, "x"]], ["Divide", 1, 2]],
  ];
  const q = doubleAngleRadical(make(2), []);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.equal(doubleAngleRadical(make(3), []), undefined);
});
test("changing the inner quartic breaks the nested-radical certificate", () => {
  const Q = ["Add", 3, ["Power", "x", 4]],
    f = [
      "Divide",
      1,
      [
        "Multiply",
        Q,
        ["Sqrt", ["Add", ["Negate", ["Power", "x", 2]], ["Sqrt", Q]]],
      ],
    ];
  const q = regularAlgebraicChart(f, []);
  assert.equal(q.assess(q.value()).status, "proven");
  f[2][2][1][2] = ["Sqrt", ["Add", 2, ["Power", "x", 4]]];
  assert.equal(regularAlgebraicChart(f, []), undefined);
});
test("the logarithmic ladder binds the component constant and weight", () => {
  const A = ["Arctanh", ["Add", "a", ["Multiply", "b", ["Power", "f", "x"]]]],
    w = ["Power", "x", "m"];
  const q = mobiusLogLadder(["Multiply", w, A], ["a", "b", "f", "m"]);
  assert.equal(q.assess(q.value()).status, "proven");
  assert.equal(q.assess(q.value()[2]).status, "unchecked");
  assert.equal(
    mobiusLogLadder(["Multiply", ["Power", "x", -1], A], ["a", "b", "f"]),
    undefined,
  );
});
