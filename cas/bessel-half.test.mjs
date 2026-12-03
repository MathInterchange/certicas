import assert from "node:assert/strict";
import test from "node:test";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { checkedRequest } from "./checked-request.mjs";

const sample = eRequests.find((r) => r.id === "E64").source;
test("half-order Bessel families cover two independent half-lines and crossing intervals", () => {
  const s = checkedRequest(sample),
    value = s.value;
  const certificate = s.assess(value);
  assert.equal(certificate.status, "proven");
  assert.deepEqual(certificate.artifact.amplitudeDeterminants, ["1", "1"]);
  assert.equal(
    s.assess(["List", value[2], value[3], value[1]]).status,
    "proven",
  );
  assert.deepEqual(s.post(value), [0]);
  const incomplete = structuredClone(value);
  incomplete[1][2][1] = ["Multiply", "C1", ["Sin", "x"]];
  assert.deepEqual(s.post(incomplete), [0]);
  assert.deepEqual(s.assess(incomplete).open, ["complete_solution_family"]);
  const singular = structuredClone(value);
  singular[3][2] = singular[1][2];
  assert.equal(s.assess(singular).status, "unchecked");
  assert.equal(s.post(singular), undefined);
  const coupled = structuredClone(value);
  coupled[2][2] = coupled[1][2];
  assert.equal(s.assess(coupled).status, "unchecked");
  const imaginary = structuredClone(value);
  imaginary[2][2][2] = ["Sqrt", "x"];
  assert.equal(s.assess(imaginary).status, "unchecked");
});
test("the operator determines frequency, order and real domain", () => {
  const command = structuredClone(sample.command);
  command[1][1][1][3][1][1] = ["Multiply", 9, ["Power", "x", 2]];
  const s = checkedRequest({ command });
  assert.equal(s.assess(s.value).artifact.frequencySquared, 9);
  assert.equal(s.assess(checkedRequest(sample).value).status, "unchecked");
  assert.equal(checkedRequest({ ...sample, command }), undefined);
  command[1][1][1][3][1][2] = ["Rational", 1, 9];
  assert.equal(checkedRequest({ command }), undefined);
  assert.equal(
    checkedRequest({ ...sample, domains: { x: "complex" } }),
    undefined,
  );
  assert.equal(
    checkedRequest({ ...sample, initial: [["Equal", ["y", 1], 1]] }),
    undefined,
  );
});
