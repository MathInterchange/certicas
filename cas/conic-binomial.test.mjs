import test from "node:test";
import assert from "node:assert/strict";
import { parametricConic } from "./parametric-conic.ts";
import { nestedRadical } from "./nested-radical.ts";
import { chebyshevDifferential } from "./chebyshev-differential.ts";
const p = (a, b) => ["Power", a, b],
  r = (a, b) => ["Divide", a, b],
  m = (a, b) => ["Multiply", a, b],
  s = (a, b) => ["Add", a, b];
test("the conic retains its positive sheets, and declines an unreduced elliptic quartic", () => {
  const q = s("a", s(m("b", "x"), m("c", p("x", 2)))),
    study = parametricConic(r(["Sqrt", q], s(1, p("x", 2))), ["a", "b", "c"]);
  assert.ok(study);
  assert.equal(study.assess(0).status, "unchecked");
  assert.equal(
    parametricConic(r(1, ["Sqrt", s(1, s("x", p("x", 4)))]), []),
    undefined,
  );
});
test("each Chebyshev integer criterion and the single-moment nonelementarity claim are distinguished", () => {
  const probe = (m0, n, p0) =>
    chebyshevDifferential(m(p("x", m0), p(s("a", m("b", p("x", n))), p0)), [
      "a",
      "b",
    ]);
  for (const [m0, n, p0, expected] of [
    [r(1, 2), 3, -2, true],
    [3, 2, r(1, 3), true],
    [0, 2, r(3, 2), true],
    [0, 3, r(1, 2), false],
  ]) {
    const job = probe(m0, n, p0);
    assert.ok(job);
    const verdict = job.assess(job.value());
    assert.equal(verdict.artifact.moments[0].elementary, expected);
  }
});
test("nested radicals invert their own affine arguments in reverse order", () => {
  const inner = ["Sqrt", s("c", m("d", "x"))];
  const f = m("x", ["Sqrt", s("a", m("b", inner))]);
  const job = nestedRadical(f, ["a", "b", "c", "d"]);
  assert.ok(job);
  assert.equal(job.assess(job.value()).artifact.changes.length, 2);
  assert.equal(job.assess("x").status, "unchecked");
});
test("the circular and hyperbolic half-angle chart returns a bound rational pullback", () => {
  const f = r(["Sqrt", s("a", m("c", p("x", 2)))], s(2, "x"));
  const e = parametricConic(f, ["a", "c"]),
    h = parametricConic(f, ["a", "c"], "half-angle");
  assert.ok(e && h);
  assert.notDeepEqual(h.value(), e.value());
  assert.equal(h.assess(h.value()).status, "proven");
  assert.equal(h.assess(e.value()).status, "unchecked");
});

test("a repeated positive quadratic reduces the apparent sextic curve to a conic", () => {
  const d = ["Subtract", "a", m("b", p("x", 2))];
  const q = ["Subtract", p("a", 2), m(p("b", 2), p("x", 4))];
  const f = r(1, m(p(d, r(5, 2)), ["Sqrt", q]));
  const study = parametricConic(f, ["a", "b"]);
  assert.ok(study);
  assert.equal(study.assess(study.value()).status, "proven");
  assert.ok(
    study.premises.some(
      (v) => v.expression.source.text === JSON.stringify(["Greater", d, 0]),
    ),
  );
});

test("the generic binomial guard admits negative nonintegral q and excludes resonant q", () => {
  const f = m(p("x", "m"), p(s(2, p("x", "n")), "p"));
  const study = chebyshevDifferential(f, ["m", "n", "p"]);
  const guards = study.premises.map((p) =>
    JSON.parse(p.expression.source.text),
  );
  const guard = guards.find(
    (g) => g[0] === "Or" && g.some((v) => Array.isArray(v) && v[0] === "Not"),
  );
  assert.ok(guard);
  const noninteger = guard.find((v) => Array.isArray(v) && v[0] === "Not");
  assert.deepEqual(noninteger[1], ["Element", r(s("m", 1), "n"), "Integers"]);
});
test("an integral binomial power also clears a negative inner power", () => {
  const f = m(p("x", r(1, 2)), p(s(p("x", -2), "a"), -2));
  const p0 = chebyshevDifferential(f, ["a"]);
  assert.ok(p0);
  assert.equal(p0.assess(p0.value()).artifact.moments[0].elementary, true);
});
