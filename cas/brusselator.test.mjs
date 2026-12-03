import test from "node:test";
import assert from "node:assert/strict";
import { brusselatorResult, compileBrusselator } from "./brusselator.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";
import { judgeEJacobian } from "../benchmarks/e-recipes.mjs";

const source = (id) =>
  structuredClone(eRequests.find((v) => v.id === id).source);

test("periodic Brusselator build and 1000-point workloads, N=10 and N=50", () => {
  for (const [id, expected] of [
    ["E104", 80],
    ["E105", 400],
    ["E106", ["Rational", -8383699, 200]],
    ["E107", ["Rational", 52828301, 40]],
  ]) {
    const request = source(id),
      job = brusselatorResult(request),
      value = job.value;
    if (typeof expected === "number")
      assert.equal(value.symbolicEntries.length, expected);
    else assert.deepEqual(value, expected);
    assert.equal(job.assess(value).status, "proven");
    assert.equal(judgeEJacobian(request, value), "verified");
  }
});

test("callable differentiates the complete model at an arbitrary state", () => {
  const program = compileBrusselator(3);
  const triplets = program.evaluate([2, -3, 7, 9, 1, 11]);
  assert.equal(triplets.length, 24);
  const at = (i, j) => triplets.find(([r, c]) => r === i && c === j)?.[2] ?? 0;
  assert.deepEqual([at(0, 0), at(0, 1), at(1, 0), at(1, 1)], [-18, 4, 15, -6]);
  assert.deepEqual([at(0, 4), at(1, 5), at(0, 5), at(1, 4)], [1, 1, 0, 0]);
});

test("sample-only receipt and accidental agreement at build point cannot certify a callable", () => {
  const request = source("E104"),
    job = brusselatorResult(request);
  const value = job.value,
    original = structuredClone(value);
  delete value.symbolicEntries;
  assert.equal(judgeEJacobian(request, value), "verified");
  assert.equal(job.assess(value).status, "unchecked");
  const e = original.symbolicEntries[0];
  e[2] = ["Add", e[2], ["Subtract", "u1", ["Rational", 107, 1000]]];
  const assessment = job.assess(original);
  assert.equal(judgeEJacobian(request, original), "verified");
  assert.equal(assessment.status, "refuted");
  assert.deepEqual(assessment.point.u1, { numerator: "0", denominator: "1" });
  assert.equal(Object.keys(assessment.point).length, 20);
});

test("checks periodic wraparound, unique coordinates, state order and admissible samples", () => {
  const job = brusselatorResult(source("E104")),
    value = job.value;
  const wrap = value.symbolicEntries.findIndex(([r, c]) => r === 0 && c === 18);
  const copy = structuredClone(value);
  copy.symbolicEntries.splice(wrap, 1);
  assert.equal(job.assess(copy).status, "refuted");
  copy.symbolicEntries = value.symbolicEntries.concat([
    value.symbolicEntries[0],
  ]);
  assert.equal(job.assess(copy).status, "unchecked");
  copy.symbolicEntries = value.symbolicEntries;
  copy.entries[0][2] = 42;
  assert.equal(job.assess(copy).status, "unchecked");
  value.variables.reverse();
  assert.equal(job.assess(value).status, "unchecked");
});

test("exact sum has a separate independent proof even when approximate values pass the benchmark", () => {
  const request = source("E106"),
    job = brusselatorResult(request),
    numeric = -41918.495;
  assert.equal(judgeEJacobian(request, numeric), "verified");
  assert.equal(job.assess(numeric).status, "unchecked");
  assert.equal(job.assess(["Divide", -8383699, 200]).status, "proven");
  assert.equal(job.assess(["Rational", -8383698, 200]).status, "refuted");
});

test("checker binds the model, point sequence and requested relation", () => {
  for (const patch of [
    { D: 2 },
    { order: "grouped" },
    { point: ["u_i=0", "v_i=0"] },
    { rhs: ["0", "0"] },
    { boundary: "fixed" },
    { points: { from: 1, to: 999 } },
    { points: { from: 1, to: 1000, stride: 10 } },
    { forcing: 1 },
  ]) {
    const request = source("E106");
    Object.assign(request.recipe, patch);
    assert.equal(brusselatorResult(request), undefined);
  }
  assert.equal(
    brusselatorResult({ ...source("E104"), relation: "implies" }),
    undefined,
  );
});
