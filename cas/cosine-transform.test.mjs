import test from "node:test";
import assert from "node:assert/strict";
import { cosineTransform } from "./cosine-transform.ts";
const integral = (body, lo) => [
  "Integrate",
  body,
  ["Tuple", "x", lo, "PositiveInfinity"],
];
const bx = (b) => ["Cos", ["Multiply", b, "x"]];
const sq = ["Power", "x", 2];
test("the Cauchy cosine transform checks an independent expression and both tails", () => {
  const half = cosineTransform(integral(["Divide", bx(-1), ["Add", 1, sq]], 0));
  assert.equal(
    half.assess(["Divide", "Pi", ["Multiply", 2, "ExponentialE"]]).status,
    "proven",
  );
  assert.equal(half.assess("Pi").status, "unchecked");
  const full = cosineTransform(
    integral(["Divide", bx(3), ["Add", 4, sq]], "NegativeInfinity"),
  );
  assert.equal(
    full.assess(["Divide", ["Multiply", "Pi", ["Exp", -6]], 2]).status,
    "proven",
  );
  assert.equal(
    cosineTransform(integral(["Divide", bx(1), ["Subtract", 1, sq]], 0)),
    undefined,
  );
});
test("even Gaussian scaling, frequency, orientation and convergence", () => {
  const body = (a) => ["Multiply", bx(4), ["Exp", ["Multiply", a, sq]]];
  const full = cosineTransform(integral(body(-4), "NegativeInfinity"));
  assert.equal(
    full.assess(["Divide", ["Sqrt", "Pi"], ["Multiply", 2, "ExponentialE"]])
      .status,
    "proven",
  );
  assert.equal(cosineTransform(integral(body(4), 0)), undefined);
  assert.equal(cosineTransform(integral(body(-1), 2)), undefined);
  const half = cosineTransform(integral(body(-4), 0));
  assert.equal(half.assess(full.value).status, "unchecked");
  assert.equal(half.assess(half.value).status, "proven");
});
