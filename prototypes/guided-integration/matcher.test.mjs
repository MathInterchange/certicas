import test from "node:test";
import assert from "node:assert/strict";
import { compileRules } from "./matcher.ts";
import { parse } from "./notation.ts";

const x = (s) => parse(s, "x");
const v = { slot: "v" };
test("ordered dispatch preserves rule priority across literal and wildcard buckets", () => {
  const match = compileRules([
    { id: "generic", pattern: ["Divide", v, { slot: "w" }] },
    { id: "sin", pattern: ["Divide", ["Sin", v], v] },
    { id: "cos", pattern: ["Divide", ["Cos", v], v] },
  ]);
  assert.deepEqual(
    match(x("sin(x)/x")).matches.map((m) => m.id),
    ["generic", "sin"],
  );
  assert.deepEqual(
    match(x("sin(x)/C")).matches.map((m) => m.id),
    ["generic"],
  );
});
test("AC matching restores bindings on backtracking and returns the captured rest", () => {
  const match = compileRules(
    [
      {
        id: "r",
        pattern: ["Multiply", { slot: "a" }, v, ["Exp", v], { rest: "tail" }],
        guard: (b) => b.get("a") === 7,
      },
    ],
    "scalar-ac",
  );
  for (const s of ["x*(C*(7*exp(x)))", "exp(x)*7*C*x", "(7*x)*(exp(x)*C)"]) {
    const [m] = match(x(s)).matches;
    assert.equal(m.bindings.get("v"), "x");
    assert.deepEqual(m.bindings.get("...tail"), ["C"]);
  }
  assert.equal(match(x("7*x*exp(C)")).matches.length, 0);
});
test("structural mode preserves order and grouping, including repeated slots", () => {
  const r = { id: "r", pattern: ["Subtract", v, v] };
  const value = x("(x+C)-(C+x)");
  assert.equal(compileRules([r])(value).matches.length, 0);
  assert.equal(compileRules([r], "scalar-ac")(value).matches.length, 1);
  const ordered = compileRules([
    { id: "r", pattern: ["Add", ["Add", 1, 2], 3] },
  ]);
  assert.equal(ordered(x("1+(2+3)")).matches.length, 0);
  assert.equal(ordered(x("(1+2)+3")).matches.length, 1);
});
test("budget exhaustion is explicit and never carried to the next request", () => {
  const m = compileRules(
    [{ id: "r", pattern: ["Multiply", 1, { rest: "tail" }] }],
    "scalar-ac",
  );
  const f = x("1*x*C");
  assert.equal(m(f, 1).complete, false);
  assert.deepEqual(m(f).matches[0].bindings.get("...tail"), ["C", "x"]);
  assert.throws(() =>
    compileRules([{ id: "r", pattern: ["Divide", 1, { rest: "all" }] }]),
  );
});

test("repeated captures compare deeply nested function arguments", () => {
  let nested = "x";
  for (let i = 0; i < 64; i++) nested = ["Sin", nested];
  const match = compileRules([{ id: "same", pattern: ["Subtract", v, v] }]);
  assert.equal(match(["Subtract", nested, nested]).matches.length, 1);
  assert.equal(match(["Subtract", nested, ["Cos", nested]]).matches.length, 0);
});

test("root dispatch agrees with exhaustive operand permutations on small AC subjects", () => {
  const match = compileRules(
    [
      {
        id: "pair",
        pattern: ["Multiply", { slot: "v" }, { slot: "v" }, { rest: "others" }],
      },
    ],
    "scalar-ac",
  );
  for (const a of [1, "x", "C"])
    for (const b of [1, "x", "C"])
      for (const c of [1, "x", "C"]) {
        const expected = new Set([a, b, c]).size < 3;
        for (const subject of [
          ["Multiply", a, ["Multiply", b, c]],
          ["Multiply", ["Multiply", c, b], a],
        ]) {
          const r = match(subject);
          assert(r.complete);
          assert.equal(Boolean(r.matches.length), expected);
        }
      }
});
