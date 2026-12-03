import test from "node:test";
import assert from "node:assert/strict";
import { sineCosineTaylor } from "./composed-taylor.ts";

test("composition coefficients are checked by differentiation at the original phase", () => {
  const expr = ["Sin", ["Cos", ["Add", 2, "y"]]];
  for (const order of [0, 1, 7, 15]) {
    const s = sineCosineTaylor(expr, "y", 0, order);
    const f = s.value();
    assert.equal(s.assess(f).status, "proven");
    assert.equal(
      s.assess(["Add", f, ["Power", "y", order + 1]]).status,
      "unchecked",
    );
    assert.equal(
      s.assess(["Add", f, order === 0 ? 1 : ["Power", "y", order]]).status,
      "unchecked",
    );
    assert.equal(s.assess("U").status, "unchecked");
    assert.equal(s.assess(0.7).status, "unchecked");
  }
  assert.equal(sineCosineTaylor(expr, "x", 0, 1), undefined);
});

import { checkedRequest } from "./checked-request.mjs";
test("the checked Series request binds the requested order and variable", () => {
  const cmd = [
    "Normal",
    ["Series", ["Sin", ["Cos", ["Add", 1, "x"]]], "x", 0, 3],
  ];
  const s = checkedRequest({ command: cmd });
  assert.equal(s.assess(s.value).status, "proven");
  assert.equal(
    checkedRequest({
      command: cmd,
      requiredForm: "polynomial through degree 9",
    }),
    undefined,
  );
});
