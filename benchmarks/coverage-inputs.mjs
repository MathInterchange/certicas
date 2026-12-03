// MathJSON transcriptions of the pinned D and E requests. For E the
// reference checker is selected by both its index and its original name.
import { polynomialJobs } from "./polynomials.mjs";
import { primitiveJobs } from "./primitives.mjs";
const x = "x",
  power = (n) => ["Power", x, n],
  sq = power(2),
  fourth = power(4);
const sqrt = (v) => ["Sqrt", v],
  add = (a, b) => ["Add", a, b],
  sub = (a, b) => ["Subtract", a, b],
  mul = (a, b) => ["Multiply", a, b],
  div = (a, b) => ["Divide", a, b];
export const dPolynomial = {
  ...polynomialJobs[0],
  id: "D1",
  family: "D",
  index: 1,
  operation: "factor_polynomial",
};
export const suitePrimitives = [
  {
    ...primitiveJobs.find((j) => j.id === "B24"),
    id: "D13",
    family: "D",
    index: 13,
    original: "integrate exp(-x^2) (erf)",
  },
  ...[
    ["sqrt(tan x)", sqrt(["Tan", x])],
    [
      "Chebyshev's pseudo-elliptic integral",
      div(x, sqrt(sub(sub(add(fourth, mul(10, sq)), mul(96, x)), 71))),
    ],
    [
      "An arctangent of a radical",
      div(sub(sq, 1), mul(add(sq, 1), sqrt(add(fourth, 1)))),
    ],
    ["A quintic denominator", div(1, add(sub(power(5), x), 1))],
    ["A fourth root", div(1, ["Power", add(1, fourth), div(1, 4)])],
    ["Parts, twice", mul(sq, ["Power", ["Arcsin", x], 2])],
    [
      "Exponential and logarithm (Risch)",
      div(mul(["Exp", x], add(1, mul(x, ["Ln", x]))), x),
    ],
    ["A Bessel function, to Struve functions", mul(sq, ["BesselJ", 0, x])],
    ["The error function squared", ["Power", ["Erf", x], 2]],
  ].map(([original, source], i) => ({
    id: "E" + (i + 1),
    family: "E",
    index: i + 1,
    original,
    source,
    operation: "integrate",
  })),
];

const seventh = (v) => ["Power", v, 7];
export const suitePolynomials = [
  {
    id: "E50",
    index: 50,
    distinct: 8,
    source: ["Subtract", ["Power", "x", 105], 1],
    points: [{ x: 0.7 }],
  },
  {
    id: "E51",
    index: 51,
    distinct: 4,
    source: [
      "Subtract",
      [
        "Subtract",
        ["Subtract", seventh(["Add", "x", "y", "z"]), seventh("x")],
        seventh("y"),
      ],
      seventh("z"),
    ],
    points: [{ x: 0.7, y: 0.4, z: 0.3 }],
  },
].map((j) => ({ ...j, family: "E", operation: "factor_polynomial" }));
