import test from "node:test";
import assert from "node:assert/strict";
import { evaluate, encloseSpecial } from "../dist/index.js";

const context = { domains: { x: "R" }, premises: [], settings: {} };
const compute = (input) => ({
  context,
  input,
  operation: "compute",
  relation: "defined_and_equal",
});
const primitive = {
  context,
  operation: "integrate",
  variable: "x",
  relation: "derivative_equals_input",
  input: ["Divide", 1, "x"],
};
test("math, independent assessment and an exact domain on the public entry point", async () => {
  for (const [req, expected] of [
    [compute(["Expand", ["Power", "x", 2]]), ["Power", "x", 2]],
    [
      {
        ...compute(["FactorInteger", 360]),
        context: { ...context, domains: {} },
      },
      ["List", ["Tuple", 2, 3], ["Tuple", 3, 2], ["Tuple", 5, 1]],
    ],
    [
      {
        ...compute(["Power", "x", 2]),
        operation: "differentiate",
        variable: "x",
      },
      ["Multiply", 2, "x"],
    ],
  ]) {
    const { result, trace } = await evaluate(req);
    assert.deepEqual(result, expected);
    assert.equal(trace.summary.status, "valid");
    assert.ok(trace.steps[0].assessment.evidence.binding);
  }
  assert.ok(
    encloseSpecial({ head: "Polygamma", order: 1, argument: [1, 1] })[0] > 1,
  );
});
test("missing and supplied premises bind different claims", async () => {
  const { trace: open } = await evaluate(primitive);
  assert.equal(open.summary.status, "incomplete");
  assert.deepEqual(
    JSON.parse(
      open.steps[0].assessment.remaining[0].description.params.condition.source
        .text,
    ),
    ["NotEqual", "x", 0],
  );
  const { trace } = await evaluate({
    ...primitive,
    context: {
      ...context,
      premises: [
        ["Greater", "x", -100],
        ["NotEqual", "x", 0],
      ],
    },
  });
  assert.equal(trace.summary.status, "valid");
  assert.deepEqual(trace.summary.used, ["p2"]);
  assert.deepEqual(trace.context.received[0].premises, []);
  await expectError(
    evaluate({ ...primitive, relation: "equal_up_to_constant" }),
  );
  await expectError(
    evaluate({ ...primitive, context: { ...context, domains: {} } }),
  );
  await expectError(
    evaluate({
      ...primitive,
      context: { ...context, settings: { complex_mode: 1 } },
    }),
  );
});

async function expectError(promise) {
  const result = await promise;
  assert.ok(result.error?.code);
  assert.equal(result.trace, undefined);
}

test("seeded malformed JSON corpus always yields a diagnostic without a trace", async () => {
  let state = 0x9ca5;
  const next = () => (state = (Math.imul(1664525, state) + 1013904223) >>> 0);
  const patches = [
    (r, n) => {
      r.input = ["Power", "x", n, 0];
    },
    (r) => {
      r.context.domains = { x: "unknown" };
    },
    (r) => {
      r.context.settings = [];
    },
    (r) => {
      r.operation = null;
    },
    (r) => {
      r.variable = {};
    },
    (r) => {
      r.relation = ["defined_and_equal"];
    },
    (r) => {
      r.input = ["Expand", ["Sqrt"]];
    },
    (r, n) => {
      r.context.premises = [{ num: n }];
    },
    (r) => {
      r.input = ["Expand", "undeclared"];
    },
    (r) => {
      r.context.domains = { Pi: "R" };
    },
    (r) => {
      r.extra = true;
    },
    (r) => {
      r.input = ["List", null];
    },
  ];
  for (let i = 0; i < 512; i++) {
    const term = ["Multiply", next() % 31, ["Power", "x", 1 + (next() % 6)]];
    const r = structuredClone(compute(["Expand", term]));
    patches[i % patches.length](r, next() % 20);
    const reply = await evaluate(i % 2 ? r : JSON.stringify(r));
    assert.ok(reply.error?.code);
    assert.equal(reply.trace, undefined);
  }
  let read = false;
  const accessor = {
    get input() {
      read = true;
      return 0;
    },
  };
  for (const request of [accessor, "[", null, undefined, NaN])
    await expectError(evaluate(request));
  assert.equal(read, false);
  const cyclic = compute("x");
  cyclic.input = cyclic;
  await expectError(evaluate(cyclic));
});

test("valid generated differentiations retain their exact claim bindings", async () => {
  for (const degree of [2, 3, 5, 7]) {
    const req = {
      ...compute(["Power", "x", degree]),
      operation: "differentiate",
      variable: "x",
    };
    const r = await evaluate(JSON.stringify(req));
    assert.equal(r.trace.summary.status, "valid");
    assert.deepEqual(r.result, [
      "Multiply",
      degree,
      degree === 2 ? "x" : ["Power", "x", degree - 1],
    ]);
    const { createHash } = await import("node:crypto");
    const sort = (v) =>
      Array.isArray(v)
        ? v.map(sort)
        : v && typeof v === "object"
          ? Object.fromEntries(
              Object.keys(v)
                .sort()
                .map((k) => [k, sort(v[k])]),
            )
          : v;
    const { receipt, proposal, assessment } = r.trace.steps[0];
    assert.equal(
      createHash("sha256")
        .update(
          JSON.stringify(sort({ context: r.trace.context, receipt, proposal })),
        )
        .digest("hex"),
      assessment.evidence.binding,
    );
  }
});

test("distinct time and allocation limits discard partial results and release the worker", async () => {
  const q = compute(["Expand", ["Power", ["Add", "a", ["Add", "b", "c"]], 24]]);
  q.context = { ...context, domains: { a: "R", b: "R", c: "R" } };
  const limited = await evaluate(q, {
    memoryBytes: 1024 * 1024,
    timeMs: 20000,
  });
  assert.equal(limited.error?.code, "memory_budget");
  assert.equal(limited.trace, undefined);
  const expired = await evaluate(q, { timeMs: 1 });
  assert.equal(expired.error?.code, "time_budget");
  assert.equal(expired.result, undefined);
  assert.equal(
    (await evaluate(compute(["Expand", "x"]))).trace.summary.status,
    "valid",
  );
});
