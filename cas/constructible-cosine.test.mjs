import test from "node:test";
import assert from "node:assert/strict";
import { checkedRequest } from "./checked-request.mjs";
for (const p of [5, 17])
  test(
    "the principal radical for the regular " + p + "-gon is isolated exactly",
    () => {
      const req = {
        command: ["Simplify", ["Cos", ["Divide", ["Multiply", 2, "Pi"], p]]],
        requiredForm: "expression in square roots",
      };
      const s = checkedRequest(req);
      const proof = s.assess(s.value);
      assert.equal(proof.status, "proven");
      assert.equal(proof.artifact.cyclotomicResidual.terms.length, 0);
      assert.equal(
        s.assess(["Add", s.value, ["Rational", 1, 1000]]).status,
        "unchecked",
      );
      assert.equal(s.assess(["Negate", s.value]).status, "refuted");
      assert.equal(s.assess(["Sqrt", -1]).status, "unchecked");
      assert.equal(s.assess(req.command[1]).status, "unchecked");
    },
  );
