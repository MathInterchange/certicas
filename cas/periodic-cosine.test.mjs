import assert from "node:assert/strict";
import test from "node:test";
import { checkedRequest } from "./checked-request.mjs";
import { eRequests } from "../benchmarks/e-requests.mjs";
const src = () => structuredClone(eRequests.find((r) => r.index === 44).source);
const image = (n, d, step = 2, k = "j") => [
  "ImageSet",
  [
    "Function",
    ["Multiply", "Pi", ["Add", ["Divide", n, d], ["Multiply", step, k]]],
    k,
  ],
  "Integers",
];
test("complete cosine solutions compare residue classes and the integer lattice", () => {
  const req = src(),
    s = checkedRequest(req);
  assert.equal(
    s.assess(["Union", image(7, 3, -2), image(5, 3)]).status,
    "proven",
  );
  assert.equal(s.assess(image(1, 3)).status, "unchecked");
  assert.equal(
    s.assess(["Union", image(1, 3, 4), image(-1, 3)]).status,
    "unchecked",
  );
  const wrong = structuredClone(s.value);
  wrong[1][2] = "RealNumbers";
  assert.equal(s.assess(wrong).status, "unchecked");
  for (const r of [1, -1, 0]) {
    req.command[1][2] = r;
    const t = checkedRequest(req);
    assert.equal(t.assess(t.value).status, "proven");
    assert.equal(t.value[0], r === 0 ? "Union" : "ImageSet");
  }
  assert.equal(
    checkedRequest({ ...req, domains: { x: "complex" } }),
    undefined,
  );
});
