import test from "node:test";
import assert from "node:assert/strict";
import { torusTraceRank } from "./torus-count.ts";
import { proposeGroebner } from "./groebner.ts";
import { cyclicCount } from "./cyclic-count.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";
test("weighted trace rank discards zero coordinates and counts distinct points with multiplicities present", () => {
  const ideal = {
    variables: ["x", "y"],
    order: "grevlex",
    characteristic: 0,
    polynomials: ["x^3-2*x^2+x", "y^2+1"],
  };
  assert.deepEqual(torusTraceRank(ideal, proposeGroebner(ideal)), {
    quotientDimension: 6,
    torusPoints: 2,
  });
});
test("cyclic projective charts certify all complex lifts for nonzero product", () => {
  const source = eRequests.find((v) => v.id === "E53").source;
  const s = cyclicCount(source);
  assert.equal(s.value, 156);
  const proof = s.assess(156);
  assert.equal(proof.status, "proven");
  assert.equal(proof.artifact.torusPoints, 26);
  assert.equal(s.assess(168).status, "unchecked");
  const scaled = structuredClone(source);
  scaled.command[1][1].at(-1)[2] = -64;
  assert.equal(cyclicCount(scaled).value, 156);
  const altered = structuredClone(scaled);
  altered.command[1][1][1][2] = 1;
  assert.equal(cyclicCount(altered), undefined);
  scaled.command[1][1].at(-1)[2] = 0;
  assert.equal(cyclicCount(scaled), undefined);
});
