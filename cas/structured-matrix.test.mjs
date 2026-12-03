import test from "node:test";
import assert from "node:assert/strict";
import { structuredMatrix } from "./structured-matrix.ts";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => structuredClone(eRequests.find((v) => v.index === i).source);
const mat = (rows) => ["List", ...rows.map((r) => ["List", ...r])];
test("the eigenvalue multiset reconstructs the symbolic characteristic determinant", () => {
  const s = checkedRequest(src(77)),
    r = ["Divide", ["Sqrt", 8], 2];
  assert.equal(
    s.assess(["List", "a", ["Add", "a", r], ["Subtract", "a", r]]).status,
    "proven",
  );
  assert.equal(
    s.assess(["List", "a", "a", ["Subtract", "a", r]]).status,
    "unchecked",
  );
  const req = src(77);
  req.command[1] = mat([
    ["a", 0],
    [0, "a"],
  ]);
  assert.equal(checkedRequest(req).assess(["List", "a", "a"]).status, "proven");
  req.command[1] = mat([
    ["a", 2],
    [1, "a"],
  ]);
  assert.equal(checkedRequest(req), undefined);
});
test("Vandermonde factors may be rescaled and reordered while their unit accounts for sign", () => {
  const s = checkedRequest(src(80)),
    raw = structuredClone(s.value);
  raw[2] = ["List", ...raw[2].slice(1).reverse()];
  raw[2][1][1] = ["Negate", raw[2][1][1]];
  raw[1] = -1;
  assert.equal(s.assess(raw).status, "proven");
  raw[1] = 1;
  assert.equal(s.assess(raw).status, "unchecked");
  const bad = src(80);
  bad.command[1][1][1][4] = 0;
  assert.equal(checkedRequest(bad), undefined);
});

test("the exponential checks the orientation, scalar shift and full polynomial phase", () => {
  const req = src(79),
    study = checkedRequest(req);
  const c = ["Cos", ["Negate", "t"]],
    s = ["Sin", "t"];
  assert.equal(
    study.assess(
      mat([
        [c, s],
        [["Sin", ["Negate", "t"]], c],
      ]),
    ).status,
    "proven",
  );
  assert.equal(
    study.assess(
      mat([
        [c, s],
        [s, c],
      ]),
    ).status,
    "unchecked",
  );
  assert.equal(
    study.assess(
      mat([
        [1, 0],
        [0, 1],
      ]),
    ).status,
    "unchecked",
  );
  assert.equal(
    study.assess(
      mat([
        ["C", "S"],
        [["Negate", "S"], "C"],
      ]),
    ).status,
    "unchecked",
  );
  req.recipe.matrix = [
    [2, ["Square", "t"]],
    [["Negate", ["Multiply", "t", "t"]], 2],
  ];
  const shifted = checkedRequest(req);
  assert.equal(shifted.assess(shifted.value).status, "proven");
  assert.equal(shifted.assess(study.value).status, "unchecked");
  req.recipe.matrix[1][1] = 3;
  assert.equal(checkedRequest(req), undefined);
  req.recipe.matrix = [
    [0, 0],
    [0, 0],
  ];
  assert.equal(
    checkedRequest(req).assess(
      mat([
        [1, 0],
        [0, 1],
      ]),
    ).status,
    "proven",
  );
});

test("an unconstrained diagonal shift has a polynomial spectrum over the complex numbers", () => {
  const q = structuredMatrix({
    command: ["Eigenvalues", ["List", ["List", "b", 2], ["List", 2, "b"]]],
  });
  assert.deepEqual(q.domains, { b: "complex" });
  assert.equal(q.assess(q.value).status, "proven");
  assert.equal(q.assess(["List", "b", "b"]).status, "unchecked");
});
