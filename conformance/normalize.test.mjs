import test from "node:test";
import assert from "node:assert/strict";
import { compileProfile } from "./normalize.mts";
const sym = (cd, name) => ({ kind: "OMS", cd, name }),
  variable = (name) => ({ kind: "OMV", name });
const int = (integer) => ({ kind: "OMI", integer });
const add = (...args) => ({
  kind: "OMA",
  applicant: sym("arith1", "plus"),
  arguments: args,
});
const x = variable("x");
const catalog = {
  ruleset: "algebra",
  profiles: { default: { rules: ["add_zero"] } },
  rules: [
    {
      id: "add_zero",
      pattern: add(x, int(0)),
      replacement: x,
      conditions: [],
      verification: [{ domain: "real", certified: true, status: "proved" }],
    },
  ],
};
test("fuel counts actual rewrites and reports a reducible result at the boundary", () => {
  const normalize = compileProfile(catalog, "default", "real");
  const input = add(add(int(2), int(0)), int(0));
  assert.deepEqual(normalize(input, 0), {
    result: input,
    trace: [],
    normal: false,
  });
  assert.deepEqual(normalize(input, 1), {
    result: add(int(2), int(0)),
    trace: ["add_zero"],
    normal: false,
  });
  assert.deepEqual(normalize(input, 2), {
    result: int(2),
    trace: ["add_zero", "add_zero"],
    normal: true,
  });
  assert.deepEqual(compileProfile(catalog, "default", "complex")(input, 2), {
    result: input,
    trace: [],
    normal: true,
  });
});
