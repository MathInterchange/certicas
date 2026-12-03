import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
const u = ["u", "x", "y"],
  d = (f, s) => ["D", f, s],
  xx = d(d(u, "x"), "x"),
  xy = d(d(u, "x"), "y"),
  yx = d(d(u, "y"), "x"),
  yy = d(d(u, "y"), "y");
const study = (lhs, domains = { x: "real", y: "real" }) =>
  checkedRequest({
    domains,
    recipe: {
      kind: "classify_pde",
      variables: ["x", "y"],
      dependent: "u",
      equation: ["Equal", lhs, u],
    },
  });
test("binary principal symbols classify constant and mixed types including the vanishing symbol", () => {
  for (const [lhs, kind] of [
    [["Add", xx, yy], "Elliptic"],
    [["Subtract", xx, yy], "Hyperbolic"],
    [["Add", xx, xy, yx, yy], "Parabolic"],
    [["Subtract", xy, yx], "BelowSecondOrder"],
  ]) {
    const s = study(lhs);
    assert.equal(s.value, kind);
    assert.equal(s.assess(kind).status, "proven");
  }
  assert.equal(study(xx, { x: "complex", y: "real" }), undefined);
  const tricomi = study(["Add", ["Multiply", "y", xx], yy]);
  assert.equal(tricomi.assess(tricomi.value).status, "proven");
  const scaled = structuredClone(tricomi.value);
  scaled[3][1] = ["Multiply", 3, scaled[3][1]];
  assert.equal(tricomi.assess(scaled).status, "proven");
  const zeroLine = study(["Multiply", "x", xx]);
  assert.equal(zeroLine.assess("Parabolic").status, "unchecked");
  const wrong = structuredClone(tricomi.value);
  [wrong[4], wrong[6]] = [wrong[6], wrong[4]];
  assert.equal(tricomi.assess(wrong).status, "unchecked");
  assert.equal(study(["Multiply", xx, yy]), undefined);
});
