import test from "node:test";
import assert from "node:assert/strict";
import { definiteClassical } from "./definite-classical.ts";
import { eRequests } from "../benchmarks/e-requests.mjs";
const mul = (a, b) => ["Multiply", a, b],
  add = (a, b) => ["Add", a, b],
  div = (a, b) => ["Divide", a, b],
  sq = (a) => ["Power", a, 2],
  ln = (a) => ["Ln", a],
  sin = (a) => ["Sin", a],
  cos = (a) => ["Cos", a];
const integrate = (f, x, a, b) => ["Integrate", f, ["Tuple", x, a, b]];
test("three reflected finite integrals check canonical and submitted equivalent values", () => {
  const results = [
    [11, div(mul("Pi", ln(2)), 8)],
    [12, div(sq("Pi"), 4)],
    [13, div(mul("Pi", ln(["Rational", 1, 2])), 2)],
  ];
  for (const [id, candidate] of results) {
    const command = eRequests.find((j) => j.index === id).source.command;
    const p = definiteClassical(command),
      proof = p.assess(candidate);
    assert.equal(proof.status, "proven");
    assert.equal(p.assess(p.value).status, "proven");
    assert.equal(proof.artifact.absoluteConvergence, "proven");
    assert.deepEqual(
      [proof.artifact.lowerApproach.side, proof.artifact.upperApproach.side],
      ["right", "left"],
    );
    assert.equal(p.assess(add(candidate, 1)).status, "refuted");
    assert.equal(p.assess(mul(0, ln(-1))).status, "unchecked");
    const rev = definiteClassical(
      integrate(command[1], "x", command[2][3], command[2][2]),
    );
    assert.equal(rev.assess(["Negate", candidate]).status, "proven");
    assert.equal(rev.assess(candidate).status, "refuted");
  }
});
test("a fractional-linear reflection requires the correct endpoint and affine logarithm", () => {
  const x = "z",
    arg = add(3, mul(6, x)),
    den = add(4, mul(16, sq(x))),
    end = div(1, 2);
  const p = definiteClassical(integrate(div(ln(arg), den), x, 0, end));
  assert.equal(p.assess(div(mul("Pi", ln(18)), 64)).status, "proven");
  assert.equal(
    definiteClassical(integrate(div(ln(add(3, mul(5, x))), den), x, 0, end)),
    undefined,
  );
  assert.equal(
    definiteClassical(integrate(div(ln(arg), den), x, 0, 2)),
    undefined,
  );
  assert.equal(
    definiteClassical(integrate(div(ln(["Negate", arg]), den), x, 0, end)),
    undefined,
  );
});
test("cosine substitution handles rational scale, constant denominators and a positive radical", () => {
  const x = "y",
    phase = mul(2, x),
    amplitude = add(3, mul(4, x)),
    end = div("Pi", 2),
    top = mul(sin(phase), amplitude);
  const p = definiteClassical(integrate(div(top, 5), x, 0, end));
  assert.equal(p.assess(div(add(3, "Pi"), 5)).status, "proven");
  const radical = definiteClassical(
    integrate(div(top, add(2, mul(3, sq(cos(phase))))), x, 0, end),
  );
  const root = ["Sqrt", div(3, 2)];
  assert.equal(
    radical.assess(mul(div(add(3, "Pi"), 3), mul(root, ["Arctan", root])))
      .status,
    "proven",
  );
  assert.equal(
    definiteClassical(integrate(div(top, add(2, sq(cos(x)))), x, 0, end)),
    undefined,
  );
  assert.equal(
    definiteClassical(integrate(div(top, sq(cos(phase))), x, 0, end)),
    undefined,
  );
  assert.equal(
    definiteClassical(integrate(div(top, 5), x, 0, "Pi")),
    undefined,
  );
});
test("log-sine and log-cosine record each logarithmic singular endpoint", () => {
  const x = "u",
    phase = mul(2, x),
    quarter = div("Pi", 4),
    half = div("Pi", 2),
    arg = mul(3, sin(phase));
  const p = definiteClassical(integrate(ln(arg), x, 0, half));
  assert.equal(p.assess(mul(half, ln(div(3, 2)))).status, "proven");
  assert.deepEqual(
    [
      p.assess(p.value).artifact.identity.lowerImproper,
      p.assess(p.value).artifact.identity.upperImproper,
    ],
    [true, true],
  );
  const c = definiteClassical(integrate(ln(mul(3, cos(phase))), x, 0, quarter));
  assert.equal(c.assess(mul(quarter, ln(div(3, 2)))).status, "proven");
  assert.deepEqual(
    [
      c.assess(c.value).artifact.identity.lowerImproper,
      c.assess(c.value).artifact.identity.upperImproper,
    ],
    [false, true],
  );
  assert.equal(
    definiteClassical(integrate(ln(cos(phase)), x, 0, half)),
    undefined,
  );
  assert.equal(
    definiteClassical(integrate(ln(mul(-1, sin(phase))), x, 0, quarter)),
    undefined,
  );
  const meanZero = definiteClassical(integrate(ln(mul(2, sin(x))), x, 0, "Pi"));
  assert.equal(meanZero.assess(0).status, "proven");
});

test("integrating the exchanged Cauchy kernels proves both oriented arctangent identities", () => {
  const req = eRequests.find((j) => j.id === "E14").source.command;
  const e14 = definiteClassical(req),
    answer = div(mul(5, sq("Pi")), 96);
  assert.equal(e14.assess(answer).status, "proven");
  const unsimplified = div(
    ["Subtract", mul("Pi", ["Arctan", ["Sqrt", div(1, 3)]]), sq(div("Pi", 4))],
    2,
  );
  assert.equal(e14.assess(unsimplified).status, "proven");
  assert.equal(e14.assess(div(mul(7, sq("Pi")), 96)).status, "refuted");
  const q = sq("u"),
    root = ["Sqrt", add(8, q)],
    den = mul(root, add(4, q));
  const command = (a, b, lo = 0) =>
    integrate(div(["Arctan", a], den), "u", lo, b);
  assert.equal(
    definiteClassical(command(div(root, 2), 0, 2)).assess([
      "Negate",
      div(answer, 4),
    ]).status,
    "proven",
  );
  const inv = definiteClassical(command(div(1, root), 1));
  assert.equal(inv.assess(div(sq(["Arctan", div(1, 2)]), 8)).status, "proven");
  const general = definiteClassical(command(root, 1));
  assert.equal(
    general.assess(
      div(
        [
          "Subtract",
          mul("Pi", ["Arctan", div(1, 3)]),
          sq(["Arctan", div(1, 2)]),
        ],
        8,
      ),
    ).status,
    "proven",
  );
  assert.equal(definiteClassical(command(div(root, 2), 1)), undefined);
  assert.equal(definiteClassical(command(["Sqrt", add(q, 7)], 1)), undefined);
});
