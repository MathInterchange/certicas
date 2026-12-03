import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { translate } from "./normalize-mathjson.mjs";
test("exponential and circular Taylor jets check coefficient recurrence, degree and remainder", () => {
  for (const h of ["Exp", "Sin", "Cos"])
    for (const n of [0, 1, 6]) {
      const s = checkedRequest({
        command: ["Series", [h, ["Multiply", -3, "x"]], "x", 0, n],
        relation: "taylor_expansion",
      });
      assert.equal(s.assess(s.value).status, "proven");
      assert.equal(
        s.assess(["Add", s.value, ["Power", "x", n + 1]]).status,
        "unchecked",
      );
      assert.equal(s.assess(s.value[1]).status, "unchecked");
    }
});
test("unilateral polynomial transforms bind the convergence circle and reject an extra pole", () => {
  const s = checkedRequest({
    command: ["ZTransform", ["Power", "j", 2], "j", "w"],
    domains: { j: "integer" },
    convention: "unilateral",
  });
  const v = s.value;
  assert.equal(s.assess(translate(v)).status, "proven");
  assert.equal(
    s.assess(["ConditionalExpression", v[1], ["Greater", "w", 1]]).status,
    "unchecked",
  );
  const hole = ["Subtract", "w", 2];
  assert.equal(
    s.assess([
      v[0],
      ["Divide", ["Multiply", v[1][1], hole], ["Multiply", v[1][2], hole]],
      v[2],
    ]).status,
    "unchecked",
  );
});
