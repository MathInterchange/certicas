// Transcriptions of the executable requests at the revision in the inventory.
// Keep benchmark sample points out of the engine's symbolic problem.
import inventory from "./results/coverage-inventory.json" with { type: "json" };
const cases = new Map(
  inventory.cases.filter((c) => c.family === "E").map((c) => [c.index, c]),
);
export const eRequests = [];
function register(index, command, details = {}) {
  const c = cases.get(index);
  eRequests.push({
    id: c.id,
    index,
    family: "E",
    original: c.name,
    operation: "coverage_probe",
    source: { command, ...details },
    parameters: Object.keys(details.domains ?? {}),
  });
}
const op =
  (h) =>
  (...args) => [h, ...args];
const add = op("Add"),
  sub = op("Subtract"),
  mul = op("Multiply"),
  div = op("Divide"),
  pow = op("Power");
const neg = op("Negate"),
  sqrt = op("Sqrt"),
  sin = op("Sin"),
  cos = op("Cos"),
  tan = op("Tan"),
  exp = op("Exp"),
  ln = op("Ln");
const eq = op("Equal"),
  gt = op("Greater"),
  lt = op("Less"),
  tuple = op("Tuple"),
  list = op("List");
const x = "x",
  y = "y",
  z = "z",
  t = "t",
  s = "s",
  n = "n",
  k = "k",
  a = "a",
  b = "b",
  pi = "Pi",
  inf = "PositiveInfinity";
const q = (n, d) => ["Rational", n, d],
  half = q(1, 2),
  sq = (f) => pow(f, 2),
  cube = (f) => pow(f, 3);
const integrate = (f, v, lo, hi) => ["Integrate", f, tuple(v, lo, hi)];
const sum = (f, v, lo, hi) => ["Sum", f, tuple(v, lo, hi)];
const limit = (f, v, p) => ["Limit", ["Function", f, v], p];
const bessel0 = ["BesselJ", 0, x];
const radial = sqrt(add(sq(x), 2));
const definite = [
  [div(x, sub(exp(x), 1)), 0, inf],
  [div(ln(add(1, x)), add(1, sq(x))), 0, 1],
  [div(mul(x, sin(x)), add(1, sq(cos(x)))), 0, pi],
  [ln(sin(x)), 0, div(pi, 2)],
  [div(["Arctan", radial], mul(add(sq(x), 1), radial)), 0, 1],
  [div(cos(x), add(1, sq(x))), 0, inf],
  [mul(ln(x), ln(sub(1, x))), 0, 1],
  [mul(exp(neg(x)), sq(ln(x))), 0, inf],
  [mul(exp(neg(sq(x))), cos(mul(2, x))), "NegativeInfinity", inf],
  [div(sub(exp(neg(x)), exp(mul(-2, x))), x), 0, inf],
  [sq(["Erfc", x]), 0, inf],
  [bessel0, 0, inf],
  [mul(exp(neg(x)), bessel0), 0, inf],
  [div(1, sqrt(sub(cos(x), cos(a)))), 0, a],
];
definite.forEach(([f, lo, hi], i) =>
  register(
    10 + i,
    integrate(f, x, lo, hi),
    i === 13 ? { domains: { a: "real" }, premises: [gt(a, 0)] } : {},
  ),
);
register(24, sum(div(1, pow(n, 4)), n, 1, inf));
register(25, sum(div(sum(div(1, k), k, 1, n), sq(n)), n, 1, inf));
register(26, sum(div(pow(-1, n), cube(add(mul(2, n), 1))), n, 0, inf));
register(28, sum(div(1, mul(sq(n), ["Binomial", mul(2, n), n])), n, 1, inf));
register(29, sum(sq(["Binomial", n, k]), k, 0, n), {
  domains: { n: "integer" },
  premises: [gt(n, 0)],
});
register(31, sum(div(pow(half, n), sq(n)), n, 1, inf));
register(32, ["Product", sub(1, div(1, sq(n))), tuple(n, 2, inf)]);
register(33, [
  "Product",
  div(mul(4, sq(n)), sub(mul(4, sq(n)), 1)),
  tuple(n, 1, inf),
]);
const limits = [
  [div(sub(tan(sin(x)), sin(tan(x))), pow(x, 7)), x, 0],
  [div(pow(["Factorial", n], div(1, n)), n), n, inf],
  [mul(x, sub(pow(add(1, div(1, x)), x), "ExponentialE")), x, inf],
  [mul(exp(x), sub(exp(sub(div(1, x), exp(neg(x)))), exp(div(1, x)))), x, inf],
  [sub(div(1, sq(x)), div(1, sq(sin(x)))), x, 0],
  [div(["Gamma", add(x, half)], mul(["Gamma", x], sqrt(x))), x, inf],
  [pow(div(sin(x), x), div(1, sq(x))), x, 0],
  [div(add(x, sin(x)), x), x, inf],
];
limits.forEach(([f, v, p], i) =>
  register(
    34 + i,
    limit(f, v, p),
    i === 1 ? { domains: { n: "integer" } } : {},
  ),
);

const solve = (equations, variables) => ["Solve", equations, variables];
const simplify = op("Simplify"),
  D = op("D");
const poly6 = add(
  pow(x, 6),
  mul(6, pow(x, 4)),
  cube(x),
  mul(9, sq(x)),
  mul(3, x),
  -5,
);
function unsupported(index, operation, request, reason) {
  register(index, null, {
    recipe: { kind: operation, ...request },
    unsupported: reason,
  });
}
register(
  42,
  solve(list(eq(add(sq(x), sq(y)), 1), eq(cube(x), y)), list(x, y)),
  { domains: { x: "complex", y: "complex" } },
);
register(43, solve(eq(add(pow(x, 5), mul(-5, x), 12), 0), x), {
  domains: { x: "complex" },
  requiredForm: "all roots in radicals",
});
register(44, solve(eq(cos(x), half), x), {
  domains: { x: "real" },
  requiredForm: "complete periodic real solution set",
});
register(45, solve(eq(mul(x, exp(x)), 2), x), { domains: { x: "real" } });
register(
  46,
  solve(
    list(
      eq(add(x, y, z), 6),
      eq(add(mul(x, y), mul(y, z), mul(z, x)), 11),
      eq(mul(x, y, z), 6),
    ),
    list(x, y, z),
  ),
);
register(47, solve(lt(add(pow(x, 4), mul(-5, sq(x)), 4), 0), x), {
  domains: { x: "real" },
});
register(48, solve(lt(add(["Abs", sub(x, 1)], ["Abs", add(x, 2)]), 5), x), {
  domains: { x: "real" },
});
// A monic quadratic is strictly positive on the real line iff its discriminant is negative.
const quadratic = add(sq(x), mul(b, x), 1);
register(49, solve(lt(["Discriminant", quadratic, x], 0), b), {
  domains: { b: "real" },
  problem: ["ForAll", ["Element", x, "RealNumbers"], gt(quadratic, 0)],
});
const cyclic = Array.from({ length: 6 }, (_, i) => "c" + (i + 1));
const cycles = Array.from({ length: 5 }, (_, m) =>
  eq(
    add(
      ...cyclic.map((_, i) => {
        const factors = Array.from(
          { length: m + 1 },
          (_, j) => cyclic[(i + j) % 6],
        );
        return factors.length === 1 ? factors[0] : mul(...factors);
      }),
    ),
    0,
  ),
);
register(
  53,
  ["Length", solve(list(...cycles, eq(mul(...cyclic), 1)), list(...cyclic))],
  {
    domains: Object.fromEntries(cyclic.map((v) => [v, "complex"])),
    requiredForm: "number of all complex solutions",
  },
);
register(54, ["Resultant", add(x, neg(sq(t)), 1), add(y, neg(cube(t)), t), t]);
unsupported(
  55,
  "polynomial_decomposition",
  { polynomial: poly6, variable: x, components: 2, minimumDegree: 2 },
  "No polynomial functional-decomposition operator in the installed Compute Engine",
);
const cbrt = (f) => ["Root", f, 3];
register(
  56,
  simplify(sub(sub(sqrt(add(5, mul(2, sqrt(6)))), sqrt(2)), sqrt(3))),
);
register(
  57,
  simplify(
    add(
      cbrt(sub(cbrt(2), 1)),
      neg(cbrt(q(1, 9))),
      cbrt(q(2, 9)),
      neg(cbrt(q(4, 9))),
    ),
  ),
);
register(
  58,
  simplify(add(...[2, 4, 6].map((j) => cos(div(mul(j, pi), 7))), half)),
);
// Successive eliminations give the eight distinct sign conjugates. The form
// of the requested output (minimal polynomial) is independently checkable.
const eliminate5 = sub(sq(sub(sub(x, "u"), "v")), 5);
register(
  59,
  [
    "Resultant",
    ["Resultant", eliminate5, sub(sq("u"), 2), "u"],
    sub(sq("v"), 3),
    "v",
  ],
  {
    problem: {
      operation: "minimal_polynomial",
      number: add(sqrt(2), sqrt(3), sqrt(5)),
      variable: x,
    },
  },
);
register(
  60,
  simplify(
    sub(sub(div(sin(mul(3, x)), sin(x)), div(cos(mul(3, x)), cos(x))), 2),
  ),
);
register(61, simplify(cos(div(mul(2, pi), 17))), {
  requiredForm: "expression in square roots",
});
register(62, simplify(sub(["Arccos", cos(x)], sub(mul(2, pi), x))), {
  domains: { x: "real" },
  premises: [gt(x, pi), lt(x, mul(2, pi))],
});
const Y = ["y", x],
  Y1 = D(Y, x),
  Y2 = D(Y1, x);
const initialDerivative = ["Apply", ["Derivative", "y", 1], 0];
const ode = (index, equation, initial = []) =>
  register(index, ["DSolve", list(equation, ...initial), "y", x], {
    equation,
    initial,
  });
ode(63, eq(Y2, mul(x, Y)));
ode(64, eq(add(mul(sq(x), Y2), mul(x, Y1), mul(sub(sq(x), q(1, 4)), Y)), 0));
ode(65, eq(Y1, add(sq(x), sq(Y))));
ode(66, eq(mul(Y, Y2), sq(Y1)));
ode(67, eq(add(mul(sq(x), Y2), mul(-3, x, Y1), mul(4, Y)), mul(sq(x), ln(x))));
ode(68, eq(add(Y1, Y), mul(x, cube(Y))));
ode(69, eq(Y2, mul(add(sq(x), 1), Y)));
ode(70, eq(sub(Y2, mul(add(sq(x), 1), Y)), mul(x, exp(neg(div(sq(x), 2))))), [
  eq(["y", 0], 0),
  eq(initialDerivative, 1),
]);
ode(71, eq(Y1, add(x, sq(Y))));
ode(72, eq(add(Y2, sin(Y)), 0), [eq(["y", 0], a), eq(initialDerivative, 0)]);
ode(73, eq(add(Y2, Y, cube(Y)), 0), [
  eq(["y", 0], a),
  eq(initialDerivative, 0),
]);
const uxy = ["u", x, y],
  uxt = ["u", x, t];
unsupported(
  75,
  "solve_pde",
  {
    dependent: "u",
    variables: [x, y],
    equation: eq(add(D(uxy, x), mul(2, D(uxy, y))), 0),
    goal: "general solution",
  },
  "DSolve accepts ordinary differential equations with one independent variable",
);
unsupported(
  76,
  "solve_pde",
  {
    dependent: "u",
    variables: [x, t],
    equation: eq(D(uxt, t), D(D(uxt, x), x)),
    initial: [eq(["u", x, 0], sin(x))],
    boundary: [eq(["u", 0, t], 0), eq(["u", pi, t], 0)],
    spatialInterval: [0, pi],
    initialTime: 0,
  },
  "DSolve accepts ordinary differential equations with one independent variable",
);
const matrix = (rows) => list(...rows.map((row) => list(...row)));
register(
  77,
  [
    "Eigenvalues",
    matrix([
      [a, 1, 0],
      [1, a, 1],
      [0, 1, a],
    ]),
  ],
  { domains: { a: "real" } },
);
unsupported(
  78,
  "jordan_form",
  {
    matrix: [
      [5, 4, 2, 1],
      [0, 1, -1, -1],
      [-1, -1, 3, 0],
      [1, 1, -1, 2],
    ],
  },
  "No Jordan-form operator in the installed Compute Engine",
);
unsupported(
  79,
  "matrix_exponential",
  {
    matrix: [
      [0, t],
      [neg(t), 0],
    ],
    variable: t,
  },
  "No matrix-exponential operator in the installed Compute Engine",
);
const vandermonde = matrix(
  [a, b, x, y, z].map((v) => [1, v, sq(v), cube(v), pow(v, 4)]),
);
register(80, ["Factor", ["Determinant", vandermonde]], {
  requiredForm: "ten factors over the rationals",
});
unsupported(
  81,
  "smith_normal_form",
  {
    ring: "integers",
    matrix: [
      [2, 4, 4],
      [-6, 6, 12],
      [10, -4, -16],
    ],
  },
  "No Smith-normal-form operator in the installed Compute Engine",
);
register(82, ["FactorInteger", add(pow(2, 128), 1)]);
register(83, ["IsPrime", sub(pow(2, 521), 1)]);
// Express the actual modular equation; keep exponentiation modular inside the request.
register(84, solve(eq(["PowerMod", 5, x, 1000000007], 123456789), x), {
  domains: { x: "integer" },
  requiredForm: "an integer witness",
});

const forwardLaplace = (index, input, abscissa) =>
  register(index, integrate(mul(exp(neg(mul(s, t))), input), t, 0, inf), {
    problem: {
      operation: "laplace_transform",
      input,
      timeVariable: t,
      frequency: s,
    },
    domains: { s: "complex" },
    premises: [gt(["Real", s], abscissa)],
  });
const inverseLaplace = (index, input) =>
  unsupported(
    index,
    "inverse_laplace",
    { input, frequency: s, timeVariable: t, convention: "unilateral" },
    "No inverse Laplace transform operator in the installed Compute Engine",
  );
forwardLaplace(88, mul(sq(t), exp(neg(t)), sin(t)), -1);
inverseLaplace(89, div(1, sq(add(sq(s), 1))));
inverseLaplace(90, div(exp(neg(s)), s));
register(91, ["Normal", ["Series", ["LambertW", x], x, 0, 5]], {
  requiredForm: "polynomial through degree five",
});
register(92, simplify(["Hypergeometric2F1", 1, 1, 2, x]), {
  requiredForm: "elementary closed form",
});
register(93, simplify(mul(["Gamma", q(1, 4)], ["Gamma", q(3, 4)])));
forwardLaplace(94, ["SinIntegral", t], 0);
inverseLaplace(95, div(1, sqrt(add(sq(s), 1))));
register(96, simplify(["PolyLog", 3, half]), {
  requiredForm: "exact special value",
});

const hurwitz = add(cube(s), mul(3, sq(s)), mul(3, s), 1, k);
register(
  97,
  solve(list(gt(sub(mul(3, 3), add(1, k)), 0), gt(add(1, k), 0)), k),
  {
    domains: { k: "real" },
    problem: {
      operation: "hurwitz_region",
      polynomial: hurwitz,
      variable: s,
      parameter: k,
    },
  },
);
const p = "p",
  r = "r",
  v = "v",
  w = "w";
const at = (collection, i) => ["At", collection, i];
const substitution = (f, v, a) => ["ReplaceAll", f, ["Rule", v, a]];
const unknowns = list(p, "q", r),
  Q = "q";
const symmetricMatrix = matrix([
  [at(w, 1), at(w, 2)],
  [at(w, 2), at(w, 3)],
]);
const asMatrix = (c) => [
  "Apply",
  ["Function", symmetricMatrix, w],
  ["First", c],
];
const lyapunov = solve(
  list(
    eq(add(mul(-4, Q), 1), 0),
    eq(add(p, mul(-3, Q), mul(-2, r)), 0),
    eq(add(mul(2, Q), mul(-6, r), 1), 0),
  ),
  unknowns,
);
register(98, asMatrix(lyapunov), {
  problem: {
    operation: "continuous_lyapunov",
    A: [
      [0, 1],
      [-2, -3],
    ],
    Q: [
      [1, 0],
      [0, 1],
    ],
    convention: "transpose(A)*P+P*A=-Q",
  },
});
const riccati = solve(
  list(
    eq(sub(1, sq(Q)), 0),
    eq(sub(p, mul(Q, r)), 0),
    eq(add(mul(2, Q), neg(sq(r)), 1), 0),
  ),
  unknowns,
);
const positiveDefinite = [
  "Function",
  ["And", gt(at(w, 1), 0), gt(sub(mul(at(w, 1), at(w, 3)), sq(at(w, 2))), 0)],
  w,
];
register(99, asMatrix(["Filter", riccati, positiveDefinite]), {
  problem: {
    operation: "continuous_algebraic_riccati",
    A: [
      [0, 1],
      [0, 0],
    ],
    B: [[0], [1]],
    Q: [
      [1, 0],
      [0, 1],
    ],
    R: [[1]],
    require: "positive definite P",
  },
});
const theta = "theta",
  coords = ["px", "py", theta],
  f1 = [cos(theta), sin(theta), 0],
  f2 = [0, 0, 1];
const bracket = f1.map((_, i) =>
  sub(
    add(...coords.map((v, j) => mul(D(f2[i], v), f1[j]))),
    add(...coords.map((v, j) => mul(D(f1[i], v), f2[j]))),
  ),
);
register(
  100,
  ["MatrixRank", matrix(f1.map((f, i) => [f, f2[i], bracket[i]]))],
  {
    problem: {
      operation: "lie_algebra_rank",
      coordinates: coords,
      vectorFields: [f1, f2],
    },
  },
);
const coeffs = ["c2", "c3", "c4"];
const h = add(...coeffs.map((c, j) => mul(c, pow(x, j + 2))));
const residual = add(mul(D(h, x), x, h), h, sq(x));
const coeffEquations = coeffs.map((_, j) =>
  eq(substitution(D(residual, ...Array(j + 2).fill(x)), x, 0), 0),
);
const solution = solve(list(...coeffEquations), list(...coeffs));
register(
  101,
  [
    "Apply",
    [
      "Function",
      add(...coeffs.map((_, j) => mul(at(w, j + 1), pow(x, j + 2)))),
      w,
    ],
    ["First", solution],
  ],
  {
    problem: {
      operation: "center_manifold",
      rhs: [mul(x, y), sub(neg(y), sq(x))],
      normalization: "h(0)=h'(0)=0",
      throughDegree: 4,
    },
  },
);
const nonnegative = (f) => [
  "ForAll",
  ["Element", x, "RealNumbers"],
  ["ForAll", ["Element", y, "RealNumbers"], ["GreaterEqual", f, 0]],
];
register(
  102,
  nonnegative(add(pow(x, 4), mul(-2, sq(x), y), sq(y), sq(x), mul(-2, x), 1)),
  { requiredForm: "nonnegativity proof by sums of squares" },
);
register(
  103,
  nonnegative(
    add(mul(pow(x, 4), sq(y)), mul(sq(x), pow(y, 4)), mul(-3, sq(x), sq(y)), 1),
  ),
  { requiredForm: "nonnegativity proof" },
);
for (const [index, cells, output] of [
  [104, 10, "callable"],
  [105, 50, "callable"],
  [106, 10, "trace sum"],
  [107, 50, "trace sum"],
]) {
  register(index, null, {
    recipe: {
      kind: "brusselator_jacobian",
      cells,
      output,
      points: output === "callable" ? [7] : { from: 1, to: 1000 },
      boundary: "periodic",
      order: "u1,v1,...,uN,vN",
      D: 1,
      rhs: [
        "1+u_i^2*v_i-4*u_i+(u_next-2*u_i+u_previous)",
        "3*u_i-u_i^2*v_i+(v_next-2*v_i+v_previous)",
      ],
      point: ["u_i=0.1*i+0.001*k", "v_i=0.2*i+0.002*k"],
    },
  });
}
register(108, simplify(sub(sub(sqrt(add(3, mul(2, sqrt(2)))), 1), sqrt(2))));
register(109, simplify(sub(sub(cbrt(add(7, mul(5, sqrt(2)))), 1), sqrt(2))));
register(110, simplify(sub(add(ln(2), ln(3)), ln(6))));
register(111, simplify(sub(exp(ln(2)), 2)));
register(112, simplify(sub(sin(div(pi, 6)), half)));
register(113, simplify(add(sub(sq(sqrt(2)), 2), div(1, pow(10, 30)))));
register(
  114,
  simplify(sub(exp(mul(pi, sqrt(163))), { num: "262537412640768744" })),
);
