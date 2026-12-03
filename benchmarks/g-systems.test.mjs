import {
  inverseMultiplication,
  quotientCoordinates,
} from "./quotient-coordinates.mjs";
import { createHash } from "node:crypto";
import { checkGraphRelations, graphDegree } from "./graph-degree.mjs";
import { SparseRing } from "../cas/sparse.ts";
import { gunzipSync } from "node:zlib";
import { readFileSync } from "node:fs";
import { parseIdealPolynomial, verifyGroebner } from "../cas/groebner.ts";
import test from "node:test";
import assert from "node:assert/strict";
import { gJobs, evaluateG, replayG } from "./g-systems.mjs";
const checkout = process.env.BENCHMARK_CHECKOUT;
test(
  "pinned G registry preserves both fields, variable order, exact source strings and hard budgets",
  { skip: !checkout },
  async () => {
    const jobs = gJobs(checkout);
    assert.equal(jobs.length, 37);
    assert.equal(new Set(jobs.map((j) => j.id)).size, 37);
    for (let i = 0; i < 32; i += 2) {
      assert.equal(jobs[i].source.characteristic, 0);
      assert.equal(jobs[i + 1].source.characteristic, 1073741827);
      assert.deepEqual(
        jobs[i].source.polynomials,
        jobs[i + 1].source.polynomials,
      );
      assert.deepEqual(jobs[i].source.variables, jobs[i + 1].source.variables);
    }
    assert.deepEqual(
      jobs.slice(32).map((j) => j.upstreamBudgetSeconds),
      [600, 3600, 600, 600, 600],
    );
    assert.equal(jobs[34].source.variables.at(-1), "x10");
    assert.ok(jobs[28].source.polynomials.some((s) => s.includes("24//5")));
    for (const j of jobs.slice(10, 14)) {
      const attempts = [];
      const result = await evaluateG(
        { ...j, mode: "kernel", budgetMs: 10000 },
        () => assert.fail(),
        (r) => attempts.push(r),
      );
      assert.equal(result.value.basis.length, j.index <= 12 ? 7 : 20);
      assert.equal(result.benchmarkVerdict, "verified");
      assert.equal(result.trace.summary.status, "valid");
      assert.equal(attempts.length, 1);
      const check = await replayG(j.source, result.value, attempts[0]);
      assert.equal(check.trace.summary.status, "valid");
    }
  },
);
test("unavailable Compute Engine operations produce no engine receipt", async () => {
  const attempts = [];
  const res = await evaluateG(
    {
      source: {
        variables: ["x"],
        polynomials: ["x^2"],
        characteristic: 0,
        order: "grevlex",
      },
      mode: "compute-engine",
      budgetMs: 10,
    },
    () => ({ engine: { lookupDefinition: () => undefined }, version: "test" }),
    (r) => attempts.push(r),
  );
  assert.equal(res.stage, "backend-capability");
  assert.equal(res.outcome, "unsupported");
  assert.deepEqual(attempts, []);
});

test("the sparse inverse recovers quotient coordinates exactly and rejects zero divisors", () => {
  const p = 101n,
    source = {
      characteristic: Number(p),
      variables: ["y"],
      polynomials: [],
      order: "grevlex",
    };
  const make = (text) =>
    quotientCoordinates([parseIdealPolynomial(source, text)], 3, p, () => {});
  const algebra = make("y^3 + y + 1"),
    stats = {};
  const solve = inverseMultiplication(algebra, 0, p, () => {}, stats);
  assert.equal(stats.inverseRank, 3);
  for (const vector of [
    [1n, 0n, 0n],
    [0n, 1n, 0n],
    [0n, 0n, 1n],
    [7n, 23n, 98n],
  ]) {
    const preimage = solve(
      new Map(vector.map((v, i) => [i, v]).filter(([, v]) => v !== 0n)),
    );
    const product = [0n, 0n, 0n];
    for (const [i, c] of preimage) {
      for (const [j, b] of algebra.normal([algebra.standard[i][0] + 1]))
        product[j] += c * b;
    }
    assert.deepEqual(
      product.map((c) => ((c % p) + p) % p),
      vector,
    );
  }
  assert.throws(
    () => inverseMultiplication(make("y^3"), 0, p, () => {}, {}),
    /zero divisor/,
  );
});

test(
  "the archived Eco11 quotient replays over the rational coefficient variables",
  { skip: !checkout },
  () => {
    const bytes = readFileSync(
      new URL("./results/g36-scale-quotient.json.gz", import.meta.url),
    );
    const { source, reduced, proposal } = JSON.parse(gunzipSync(bytes));
    assert.deepEqual(
      source,
      gJobs(checkout).find((j) => j.id === "G36").source,
    );
    const a = ["1", ...source.variables.slice(0, -1)],
      s = a.length - 1;
    assert.deepEqual(reduced.variables, a.slice(1));
    assert.equal(reduced.characteristic, 0);
    const equations = Array.from({ length: s - 1 }, (_, i) => {
      const lag = i + 1;
      return (
        Array.from(
          { length: s + 1 - lag },
          (_, j) => s + "*" + a[j] + "*" + a[j + lag],
        ).join(" + ") +
        " - " +
        lag +
        "*" +
        a[s]
      );
    });
    equations.push(a.join(" + "));
    assert.deepEqual(
      reduced.polynomials.map((f) => parseIdealPolynomial(reduced, f).terms),
      equations.map((f) => parseIdealPolynomial(reduced, f).terms),
    );
    const checked = verifyGroebner(reduced, proposal);
    assert.equal(checked.status, "proven");
    assert.equal(checked.artifact.dimension, 512);
    assert.equal(checked.artifact.checkedRows, 512);
    const graph = JSON.parse(
      gunzipSync(
        readFileSync(
          new URL("./results/g36-graph-degree4.json.gz", import.meta.url),
        ),
      ),
    );
    assert.equal(
      graph.archiveSHA256,
      createHash("sha256").update(bytes).digest("hex"),
    );
    const basis = proposal.basis.map((s) => parseIdealPolynomial(reduced, s));
    const slice = { requestedDegree: 4 };
    assert.deepEqual(
      graphDegree(
        basis,
        new SparseRing(source.variables, source.order),
        s,
        4,
        24_000_000,
        slice,
      ),
      graph.relations,
    );
    assert.deepEqual(slice, graph.slice);
    assert.deepEqual(
      checkGraphRelations(
        basis,
        graph.relations.map((f) => parseIdealPolynomial(source, f)),
        s,
        12_000_000,
      ),
      graph.membership,
    );
    assert.equal(graph.membership.checked, 130);
    assert.equal(graph.slice.rank, 317);
  },
);

test("graph degree relations use the requested variable order and exact rational tails", async () => {
  const quotient = {
    variables: ["a"],
    characteristic: 0,
    order: "grevlex",
    polynomials: [],
  };
  const graph = new SparseRing(["a", "t"], "grevlex");
  const basis = [parseIdealPolynomial(quotient, "a^2 - 2")];
  const stats = {};
  assert.deepEqual(graphDegree(basis, graph, 1, 2, 2000, stats), [
    "a - 2*t",
    "t^2 - 1//2",
  ]);
  const input = { ...quotient, variables: graph.variables };
  const check = (s) =>
    checkGraphRelations(basis, [parseIdealPolynomial(input, s)], 1, 2000);
  assert.equal(check("a - 2*t").failed, -1);
  assert.equal(check("a - 2*t + 1").failed, 0);
  assert.equal(stats.rank, 2);
  assert.throws(
    () => graphDegree(basis, graph, 1, 2, 1, {}),
    /operation limit/,
  );
});

test("resuming a finite-field affine lift reproduces the certified degree witnesses", async () => {
  const { continueAffine } = await import("./affine-continuation.mjs");
  const { printPolynomial } = await import("../cas/groebner.ts");
  const source = {
    order: "grevlex",
    characteristic: 101,
    variables: ["u", "v", "w"],
    polynomials: [
      "1 + u^2 + v^2 + w^2 - 5*w",
      "u + u*v + v*w - 3*w",
      "v + u*w - 2*w",
    ],
  };
  const stats = { guide: {} };
  const result = continueAffine(
    source.polynomials.map((s) => parseIdealPolynomial(source, s)),
    101n,
    100000,
    2,
    stats,
  );
  const check = verifyGroebner(source, {
    basis: result.basis.map(printPolynomial),
    pairs: [],
    degreeWitness: result.witness,
  });
  assert.equal(check.status, "proven", check.reason);
  assert.equal(check.artifact.dimension, 8);
  assert.ok(stats.lift.rows > stats.lift.checkpoint.rows);
});
