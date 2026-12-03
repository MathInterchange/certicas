// Functional requests from the pinned D declarations, in their original order.
import inventory from "./results/coverage-inventory.json" with { type: "json" };
const x = "x",
  s = "s",
  t = "t",
  one = ["Add", x, 1],
  two = ["Add", x, 2],
  sq = (v) => ["Power", v, 2];
const solve = (lhs, rhs, v) => ["Solve", ["Equal", lhs, rhs], v];
const limit = (f, p) => ["Limit", ["Function", f, x], p];
const commands = [
  [
    2,
    solve(["Cos", x], ["Rational", 1, 2], x),
    { domains: { x: "real" }, relation: "complete_solution_set" },
  ],
  [
    3,
    [
      "Solve",
      [
        "List",
        ["Equal", ["Add", ["Multiply", 21, "u"], ["Multiply", 28, "v"]], 7],
      ],
      ["List", "u", "v"],
    ],
    {
      domains: { u: "integer", v: "integer" },
      relation: "complete_solution_set",
      parameter: "k",
    },
  ],
  [
    4,
    [
      "LaplaceTransform",
      ["Multiply", ["Exp", ["Multiply", -2, t]], ["Sin", ["Multiply", 3, t]]],
      t,
      s,
    ],
  ],
  [5, ["InverseLaplaceTransform", ["Divide", 1, ["Add", sq(s), 1]], s, t]],
  [
    6,
    ["ZTransform", "n", "n", "z"],
    { domains: { n: "integer" }, convention: "unilateral" },
  ],
  [7, ["PartialFraction", ["Divide", x, ["Subtract", sq(x), 1]], x]],
  [9, limit(["Divide", ["Sin", x], x], 0)],
  [10, limit(["Power", ["Add", 1, ["Divide", 1, x]], x], "PositiveInfinity")],
  [11, ["Series", ["Exp", x], x, 0, 6], { relation: "taylor_expansion" }],
  [
    14,
    [
      "PolynomialGCD",
      ["Multiply", ["Subtract", sq(x), 1], two],
      ["Multiply", one, sq(two)],
      x,
    ],
  ],
  [
    17,
    [
      "GroebnerBasis",
      ["List", ["Subtract", ["Add", sq(x), sq("y")], 2], ["Subtract", x, "y"]],
      ["List", x, "y"],
    ],
  ],
  [
    18,
    ["Factor", ["Add", sq(x), 1], x, "ImaginaryUnit"],
    { coefficientField: "ComplexNumbers", relation: "complete_factorization" },
  ],
  [20, ["Eigenvalues", ["List", ["List", "a", 1], ["List", 1, "a"]]]],
  [
    23,
    [
      "Simplify",
      [
        "Subtract",
        ["Sin", ["Multiply", 2, x]],
        ["Multiply", 2, ["Sin", x], ["Cos", x]],
      ],
    ],
  ],
];
export const dRequests = commands.map(([index, command, details]) => ({
  id: "D" + index,
  family: "D",
  index,
  original: inventory.cases.find((j) => j.id === "D" + index).name,
  operation: "coverage_probe",
  source: { command, ...details },
}));
