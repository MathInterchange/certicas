import test from "node:test";
import assert from "node:assert/strict";
import { nestedLogMoment } from "./nested-log-moment.ts";
import { specialFunctionMoments } from "./special-function-moments.ts";
test("nested logarithms retain the component and the resonant monomial order", () => {
  const z = [
    "Ln",
    [
      "Multiply",
      "c",
      ["Power", ["Ln", ["Multiply", "d", ["Power", "x", "n"]]], "p"],
    ],
  ];
  const f = ["Multiply", ["Power", ["Multiply", "e", "x"], "m"], z],
    p = nestedLogMoment(f, ["c", "d", "e", "m", "n", "p"]);
  assert.equal(p.assess(p.value()).status, "proven");
  assert.ok(JSON.stringify(p.value()).includes("Which"));
  assert.ok(JSON.stringify(p.value()).includes("Ein"));
  assert.equal(p.assess(z).status, "unchecked");
});
test("principal Lambert W, Hurwitz and exponential integral recurrences check their orders", () => {
  for (const f of [
    ["Divide", 1, ["Power", ["LambertW", ["Multiply", "a", "x"]], 2]],
    ["Multiply", "x", ["HurwitzZeta", 2, ["Add", "a", ["Multiply", "b", "x"]]]],
    ["Divide", ["ExpIntegralE", 2, ["Multiply", "b", "x"]], "x"],
  ]) {
    const p = specialFunctionMoments(f, ["a", "b"]);
    assert.equal(p.assess(p.value()).status, "proven");
    assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
  }
});

test("dilogarithm and squared cosine-integral moments retain their special-function orders", async () => {
  const { oscillatoryIntegralMoments } =
    await import("./oscillatory-integral-moments.ts");
  const z = ["Multiply", "b", "x"],
    p = oscillatoryIntegralMoments(
      ["Multiply", ["Power", "x", 2], ["Power", ["CosIntegral", z], 2]],
      ["b"],
    );
  assert.equal(p.assess(p.value()).status, "proven");
  assert.equal(p.assess(["Negate", p.value()]).status, "unchecked");
  const l = specialFunctionMoments(
    ["Multiply", "x", ["PolyLog", 2, ["Multiply", "a", ["Power", "x", "q"]]]],
    ["a", "q"],
  );
  assert.ok(JSON.stringify(l.value()).includes("LerchPhi"));
});
