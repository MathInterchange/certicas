import test from "node:test";
import assert from "node:assert/strict";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";
import { checkCoverage } from "../benchmarks/coverage-probe.mjs";
const [pendulum, duffing] = [72, 73].map(
  (i) => eRequests.find((j) => j.index === i).source,
);
const datum = (source, angle) => {
  const command = structuredClone(source.command);
  command[1][2][2] = angle;
  return { command };
};
test("the pendulum preserves the initial turn and covers the upright equilibria", async () => {
  const s = checkedRequest(pendulum),
    v = s.value;
  assert.equal(s.assess(v).status, "proven");
  const orient = structuredClone(v);
  orient[4][2][1] = 2;
  assert.equal(s.assess(orient).status, "unchecked");
  const missing = structuredClone(v);
  missing[2] = 0;
  assert.equal(s.assess(missing).status, "unchecked");
  assert.equal(s.assess(v[4]).status, "unchecked");
  for (const angle of [
    0,
    "Pi",
    ["Multiply", -3, "Pi"],
    ["Multiply", 4, "Pi"],
  ]) {
    const c = checkedRequest(datum(pendulum, angle));
    assert.deepEqual(c.value, angle);
    assert.equal(c.assess(angle).status, "proven");
    assert.deepEqual(c.domains, { x: "real" });
  }
  const req = datum(pendulum, ["Divide", "Pi", 3]),
    general = checkedRequest(req);
  assert.equal(general.assess(general.value).status, "proven");
  const checked = await checkCoverage(pendulum, v, {
    id: "student",
    engine: "student",
    representation: "MathJSON",
  });
  assert.deepEqual(checked.trace.context.variables.map((v) => v.name).sort(), [
    "a",
    "x",
  ]);
  assert.equal(
    checkedRequest({ ...pendulum, domains: { a: "complex" } }),
    undefined,
  );
  assert.equal(
    checkedRequest({ ...pendulum, domains: { x: "real", a: "real" } }).assess(v)
      .status,
    "proven",
  );
});
test("Duffing checks the frequency, Jacobi parameter, initial conditions and denominator", () => {
  const s = checkedRequest(duffing),
    v = s.value,
    wave = v[2],
    m = wave[2];
  const scaled = structuredClone(v);
  scaled[2][2] = ["Divide", ["Multiply", 3, m[1]], ["Multiply", 3, m[2]]];
  assert.equal(s.assess(scaled).status, "proven");
  const hole = structuredClone(v);
  hole[2][2] = ["Divide", ["Multiply", "a", m[1]], ["Multiply", "a", m[2]]];
  assert.equal(s.assess(hole).status, "unchecked");
  for (const wrong of [
    ["Multiply", 2, wave],
    ["Multiply", "a", ["JacobiCN", wave[1], ["Divide", 1, 3]]],
    ["Multiply", "a", ["JacobiCN", "x", m]],
  ])
    assert.equal(s.assess(wrong).status, "unchecked");
  for (const A of [0, 1, -4, ["Divide", 1, 2], ["Divide", "Pi", 3]]) {
    const c = checkedRequest(datum(duffing, A));
    assert.equal(c.assess(c.value).status, "proven");
  }
  const cmd = structuredClone(duffing.command);
  cmd[1][3][2] = 1;
  assert.equal(checkedRequest({ command: cmd }), undefined);
});
