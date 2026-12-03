import test from "node:test";
import assert from "node:assert/strict";
import { checkQuotientRur, proposeCoordinateRur } from "./quotient-rur.ts";

test("a coordinate generates the original quotient, including each lifted variable", () => {
  const ideal = {
    order: "grevlex",
    characteristic: 0,
    variables: ["x", "y"],
    polynomials: ["x^2 - 2", "y - x"],
  };
  const v = proposeCoordinateRur(ideal);
  assert.equal(checkQuotientRur(ideal, v).quotientDimension, 2);
  assert.equal(checkQuotientRur(ideal, { ...v, elim: [-3, 0, 1] }), undefined);
  assert.equal(
    checkQuotientRur(ideal, {
      ...v,
      param: [
        [0, 2],
        [0, 1],
      ],
    }),
    undefined,
  );
  assert.equal(
    checkQuotientRur({ ...ideal, polynomials: ["x^2 - 3", "y - x"] }, v),
    undefined,
  );
  const square = { ...ideal, polynomials: ["x^2-1", "y^2-1"] };
  const form = proposeCoordinateRur(square);
  assert.equal(checkQuotientRur(square, form).quotientDimension, 4);
  assert.equal(form.linear_form.length, 3);
  assert.equal(
    checkQuotientRur(square, { ...form, linear_form: [1, 1, 1] }),
    undefined,
  );
  assert.equal(
    checkQuotientRur(square, { ...form, vars: ["x", "y", "x"] }),
    undefined,
  );
});

import { realLifts } from "./real-root-isolation.ts";
test("Sturm isolation binds real parameter roots and rational coordinate approximations", () => {
  const s = realLifts(
      [0, -2, 0, 1],
      [
        [1, 1],
        [0, 1],
      ],
    ),
    v = s.propose();
  assert.equal(v.solutions.length, 3);
  assert.equal(s.check(v.realIntervals, v.solutions), true);
  assert.equal(s.check(v.realIntervals, v.solutions.toReversed()), false);
  assert.equal(s.check(v.realIntervals.slice(1), v.solutions.slice(1)), false);
  assert.equal(
    s.check([v.realIntervals[0], ...v.realIntervals.slice(0, 2)], v.solutions),
    false,
  );
  assert.throws(() => realLifts([0, 0, 1], [[0, 1]]), /multiple/);
  assert.equal(realLifts([1, 0, 1], [[0, 1]]).check([], []), true);
});

import { checkedRequest } from "./checked-request.mjs";
test("checked RUR requests bind the original ideal, completeness and all real lifts", () => {
  const req = {
    command: [
      "RationalUnivariateRepresentation",
      ["List", ["Subtract", ["Power", "x", 2], 2], ["Subtract", "y", "x"]],
      ["List", "x", "y"],
      "RationalNumbers",
    ],
  };
  const s = checkedRequest(req),
    v = s.propose().value;
  assert.equal(s.relation, "complete_solution_set");
  assert.equal(s.assess(v).status, "proven");
  assert.equal(s.assess({ ...v, solutions: [] }).status, "unchecked");
  assert.equal(
    checkedRequest({ ...req, polynomials: ["x^2-3", "y-x"] }),
    undefined,
  );
  assert.equal(
    checkedRequest({ ...req, premises: [["Greater", "x", 0]] }),
    undefined,
  );
});
