import test from "node:test";
import assert from "node:assert/strict";
import { logCoordinateMoments } from "./log-coordinate-moments.ts";
test("Möbius log moments verify the Jacobian against the actual weight", () => {
  const u = ["Divide", ["Add", 1, "x"], ["Add", 3, "x"]],
    L = ["Add", 2, ["Multiply", 3, ["Ln", ["Multiply", 2, ["Power", u, 1]]]]];
  const input = [
    "Divide",
    1,
    ["Multiply", ["Power", ["Add", 1, "x"], 2], ["Power", L, 2]],
  ];
  const s = logCoordinateMoments(input, []);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(L).status, "unchecked");
  assert.equal(logCoordinateMoments(["Divide", "x", input[2]], []), undefined);
});
