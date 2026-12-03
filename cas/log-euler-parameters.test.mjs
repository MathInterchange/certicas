import test from "node:test";
import assert from "node:assert/strict";
import { logEulerParameters } from "./log-euler-parameters.ts";
test("Lauricella parameter derivatives bind each log direction and integer order", () => {
  const A = ["Add", 2, "x"],
    B = ["Add", 5, ["Multiply", 2, "x"]];
  const source = [
    "Multiply",
    ["Power", ["Ln", ["Divide", A, B]], "n"],
    ["Ln", ["Multiply", A, B]],
  ];
  const study = logEulerParameters(source, ["n"]);
  const v = study.value(),
    proof = study.assess(v);
  assert.equal(proof.status, "proven");
  assert.ok(
    study.premises.some((p) => p.expression.source.text.includes('"Integers"')),
  );
  assert.equal(proof.artifact.coefficientDirections, 2);
  const changed = structuredClone(v);
  changed[2][3][1][2] = 4;
  assert.equal(study.assess(changed).status, "unchecked");
});

test("a negative fractional log order cannot produce an integer-order derivative certificate", async () => {
  const { binomialLogMoment } = await import("./binomial-log-moment.ts");
  const L = ["Ln", ["Add", 2, "x"]];
  const f = [
    "Multiply",
    ["Add", 3, L],
    ["Power", ["Power", ["Add", 4, L], ["Divide", 1, 2]], -1],
  ];
  assert.equal(logEulerParameters(f, []), undefined);
  const study = binomialLogMoment(f, []);
  assert.equal(study.assess(study.value()).status, "proven");
  assert.ok(JSON.stringify(study.value()).includes("BinomialKummerMoment"));
  assert.equal(study.assess(f).status, "unchecked");
});
