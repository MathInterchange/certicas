import test from "node:test";
import assert from "node:assert/strict";
import { logBinomialSection } from "./log-binomial-section.ts";
import { integrate } from "./integrate.ts";
test("Kummer binomial sections bind the log argument, exponent guards and both coefficients", async () => {
  const l = ["Ln", ["Multiply", "c", ["Power", "x", "n"]]];
  const f = [
    "Divide",
    [
      "Multiply",
      ["Power", l, 2],
      ["Power", ["Add", ["Power", "x", "m"], ["Power", l, 3]], "p"],
    ],
    "x",
  ];
  const params = ["c", "m", "n", "p"];
  const s = logBinomialSection(f, params);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(0).status, "unchecked");
  assert.ok(
    s.premises.some((p) => p.expression.source.text.includes("Integers")),
  );
  const wrong = structuredClone(f);
  wrong[1][2][2] = -1;
  assert.equal(logBinomialSection(wrong, params), undefined);
  assert.deepEqual(
    (await integrate(f, { parameters: params })).value,
    s.value(),
  );
});
