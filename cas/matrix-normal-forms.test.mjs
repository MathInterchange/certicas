import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = (i) => structuredClone(eRequests.find((v) => v.index === i).source);
const matrix = (rows) => ["List", ...rows.map((r) => ["List", ...r])];
test("Smith certificates check positive invariant factors and the gcds of all minors", () => {
  const s = checkedRequest(src(81)),
    valid = s.assess(
      matrix([
        [2, 0, 0],
        [0, 6, 0],
        [0, 0, 12],
      ]),
    );
  assert.equal(valid.status, "proven");
  assert.deepEqual(valid.artifact.determinantalDivisors, ["2", "12", "144"]);
  assert.deepEqual(valid.artifact.minorsChecked, [9, 9, 1]);
  assert.equal(
    s.assess(
      matrix([
        [2, 0, 0],
        [0, 3, 0],
        [0, 0, 24],
      ]),
    ).status,
    "unchecked",
  );
  assert.equal(
    s.assess(
      matrix([
        [2, 0, 0],
        [0, -6, 0],
        [0, 0, -12],
      ]),
    ).status,
    "unchecked",
  );
});
test("Smith divisors handle rectangular rank-deficient integer matrices", () => {
  const req = src(81);
  req.recipe.matrix = [
    [-6, 9, 0],
    [-12, 18, 0],
  ];
  const s = checkedRequest(req);
  assert.equal(
    s.assess(
      matrix([
        [3, 0, 0],
        [0, 0, 0],
      ]),
    ).status,
    "proven",
  );
  req.recipe.matrix = [
    [0, 0],
    [0, 0],
  ];
  assert.equal(
    checkedRequest(req).assess(
      matrix([
        [0, 0],
        [0, 0],
      ]),
    ).status,
    "proven",
  );
  req.recipe.matrix = [[["Rational", 1, 2], 0]];
  assert.equal(checkedRequest(req), undefined);
});
test("Jordan certification binds the chain lengths to their own eigenvalues", () => {
  const req = src(78),
    s = checkedRequest(req),
    v = s.assess(s.value);
  assert.equal(v.status, "proven");
  assert.deepEqual(v.artifact.nullities["4"], [1, 2, 2]);
  assert.equal(
    s.assess(
      matrix([
        [4, 1, 0, 0],
        [0, 4, 0, 0],
        [0, 0, 2, 0],
        [0, 0, 0, 1],
      ]),
    ).status,
    "proven",
  );
  assert.equal(
    s.assess(
      matrix([
        [4, 0, 0, 0],
        [0, 4, 1, 0],
        [0, 0, 2, 0],
        [0, 0, 0, 1],
      ]),
    ).status,
    "unchecked",
  );
  req.recipe.matrix = [
    [2, 1, 0],
    [0, 2, 1],
    [0, 0, 2],
  ];
  const t = checkedRequest(req);
  assert.deepEqual(t.assess(t.value).artifact.nullities["2"], [1, 2, 3]);
  assert.equal(
    t.assess(
      matrix([
        [2, 1, 0],
        [0, 2, 0],
        [0, 0, 2],
      ]),
    ).status,
    "unchecked",
  );
  req.recipe.matrix = [
    [0, -1],
    [1, 0],
  ];
  assert.equal(checkedRequest(req), undefined);
});
