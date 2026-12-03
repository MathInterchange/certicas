import test from "node:test";
import assert from "node:assert/strict";
import { entireWaveAmplitude } from "./entire-wave-amplitude.ts";
test("exponential forcing changes only the primitive equation on the wave chart", () => {
  const a = ["Power", "a", "x"],
    wave = ["Power", ["Sec", "x"], "m"],
    s = entireWaveAmplitude(["Multiply", a, wave], ["a", "m"]);
  assert.equal(s.assess(s.value()).status, "proven");
  assert.equal(s.assess(wave).status, "unchecked");
  assert.ok(
    s.premises.some((p) =>
      p.expression.source.text.includes('"Greater","a",0'),
    ),
  );
  assert.equal(
    entireWaveAmplitude(["Multiply", ["Ln", "x"], wave], ["m"]),
    undefined,
  );
});
