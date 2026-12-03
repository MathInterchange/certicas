import test from "node:test";
import assert from "node:assert/strict";
import { start, exercises } from "./study.ts";
import { parse } from "./notation.ts";
const x = (s) => parse(s, "x"),
  t = (s) => parse(s, "t");
const trigMove = {
  kind: "substitute",
  value: x("cos(x)"),
  differential: x("-sin(x)"),
  transformed: t("(t^2-1)/(1+t^2)"),
};
const submit = (s, move) => s.submit(s.current(), move);

test("recognition, rejected sign, substitution, rewrite, back-substitution and final certificate", () => {
  const s = start(exercises.trig),
    initial = s.current();
  assert.equal(s.methods().candidates[0].kind, "substitute.cosine");
  assert.equal(s.methods().candidates[0].params.variable, "x");
  assert.notEqual(s.hint(1).kind, s.hint(2).kind);
  assert.equal(s.current(), initial);
  const wrong = submit(s, { ...trigMove, differential: x("sin(x)") });
  assert.equal(wrong.assessment.status, "refuted");
  assert.deepEqual(wrong.assessment.point, { x: 1, C: 0 });
  assert.equal(wrong.checks.at(-1).claim, "differential");
  assert.equal(s.current(), initial);
  assert.equal(
    submit(s, { ...trigMove, transformed: t("1") }).assessment.status,
    "refuted",
  );
  assert.equal(submit(s, trigMove).assessment.status, "proven");
  assert.equal(s.submit(initial, trigMove).assessment.status, "unchecked");
  assert.equal(
    submit(s, { kind: "rewrite", value: t("1-2/(1+t^2)") }).assessment.status,
    "proven",
  );
  const last = submit(s, { kind: "primitive", value: t("t+C-2*atan(t)") });
  assert.deepEqual(
    last.checks.map((c) => c.claim),
    ["subgoal_primitive", "original_primitive"],
  );
  assert.equal(last.assessment.status, "proven");
  assert.equal(s.certify(s.current().answer).status, "proven");
});
test("an alternative substitution is checked without an answer template", () => {
  const s = start(exercises.trig);
  assert.equal(
    submit(s, {
      kind: "substitute",
      value: x("-cos(x)"),
      differential: x("sin(x)"),
      transformed: t("(1-t^2)/(1+t^2)"),
    }).assessment.status,
    "proven",
  );
  assert.equal(
    submit(s, { kind: "primitive", value: t("2*atan(t)-t") }).assessment.status,
    "proven",
  );
});
test("integration by parts checks both derivatives, preserves the residual integral", () => {
  const s = start(exercises.parts);
  const m = {
    kind: "by_parts",
    u: x("x"),
    vPrime: x("exp(x)"),
    uPrime: 1,
    v: x("exp(x)"),
  };
  assert.equal(
    submit(s, { ...m, uPrime: 2 }).checks.at(-1).assessment.status,
    "refuted",
  );
  assert.equal(submit(s, m).assessment.status, "proven");
  assert.equal(
    submit(s, { kind: "primitive", value: x("exp(x)+5") }).assessment.status,
    "proven",
  );
  assert.equal(s.certify(x("(x-1)*exp(x)+C")).status, "proven");
  assert.equal(s.certify(x("(x+1)*exp(x)")).status, "refuted");
});
test("direct answers ignore the path and preserve original definedness", () => {
  const s = start(exercises.trig);
  assert.equal(s.certify(x("C+cos(x)-2*atan(cos(x))")).status, "proven");
  assert.equal(
    s.certify(x("cos(x)-2*atan(cos(x))+0*(x/x)")).status,
    "unchecked",
  );
  assert.equal(s.certify(["Log", "x"]).status, "unchecked");
  assert.equal(s.current().revision, 0);
  assert.throws(() => start(x("1/x")), /nonzero/);
});
test("attempts from another study and malformed inputs cannot advance", () => {
  const s = start(exercises.parts),
    other = start(exercises.parts);
  assert.equal(
    s.submit(other.current(), { kind: "primitive", value: 1 }).assessment
      .status,
    "unchecked",
  );
  assert.equal(
    submit(s, { kind: "rewrite", value: ["Add", 1] }).assessment.status,
    "unchecked",
  );
  assert.equal(s.current().revision, 0);
  assert.throws(() => x("x; process.exit()"));
  assert.throws(() => x("x^13"));
  assert.throws(() => x("9007199254740993"));
});
test("custom data, constants and arbitrary valid subgoal solutions", () => {
  const s = start(x("3*x*x"));
  assert.equal(s.certify(x("x^3+19")).status, "proven");
  assert.equal(s.certify(x("x^2+19")).status, "refuted");
  const z = start(0);
  assert.equal(
    submit(z, { kind: "primitive", value: 0 }).assessment.status,
    "proven",
  );
  assert.equal(
    submit(z, { kind: "primitive", value: 0 }).assessment.status,
    "unchecked",
  );
});

test("a local rule suggests one positioned rewrite, which goes through the exact checker", () => {
  const s = start(exercises.trig),
    initial = s.current();
  const { proposal } = s.suggestRewrite();
  assert.equal(proposal.rule, "trig.reserve_sine");
  assert.deepEqual(proposal.path, [0]);
  assert.equal(s.current(), initial);
  assert.equal(
    submit(s, { kind: "rewrite", value: proposal.after }).assessment.status,
    "proven",
  );
  assert.equal(submit(s, trigMove).assessment.status, "proven");
  assert.equal(
    submit(s, { kind: "primitive", value: t("t-2*atan(t)") }).assessment.status,
    "proven",
  );
});
