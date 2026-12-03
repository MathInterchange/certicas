export { realAlgebra as nativeBOperation } from "../cas/real-algebra.mjs";

const pow = (x, n) => ["Power", x, n],
  add = (...xs) => ["Add", ...xs],
  sub = (x, y) => ["Subtract", x, y],
  mul = (...xs) => ["Multiply", ...xs],
  div = (x, y) => ["Divide", x, y],
  square = (x) => pow(x, 2);
const x = "x",
  y = "y",
  z = "z",
  a = "a",
  b = "b";
const expandInputs = [
  ["expand (x+y)^5", pow(add(x, y), 5), 6],
  ["expand (x+y)^10", pow(add(x, y), 10), 11],
  ["expand (x+y+z)^6", pow(add(x, y, z), 6), 28],
  ["expand (x+1)^20", pow(add(x, 1), 20), 21],
  [
    "expand (x^2+3x+1)^8 (x-1)^3",
    mul(pow(add(square(x), mul(3, x), 1), 8), pow(sub(x, 1), 3)),
    20,
  ],
  [
    "expand (x+y)^3 (x-y)^3 (x+2y)^2",
    mul(pow(add(x, y), 3), pow(sub(x, y), 3), square(add(x, mul(2, y)))),
    9,
  ],
];
const simplifyInputs = [
  [
    "simplify (x^2-1)/(x-1)",
    div(sub(square(x), 1), sub(x, 1)),
    ({ x }) => x + 1,
  ],
  [
    "simplify sin^2+cos^2",
    add(square(["Sin", x]), square(["Cos", x])),
    () => 1,
  ],
  [
    "simplify tan(x)-sin(x)/cos(x)",
    sub(["Tan", x], div(["Sin", x], ["Cos", x])),
    () => 0,
  ],
  [
    "simplify (x^3-1)/(x-1)",
    div(sub(pow(x, 3), 1), sub(x, 1)),
    ({ x }) => x * x + x + 1,
  ],
  ["simplify exp(log(x))", ["Exp", ["Ln", x]], ({ x }) => x],
  [
    "simplify (a+b)^2-(a-b)^2",
    sub(square(add(a, b)), square(sub(a, b))),
    ({ a, b }) => 4 * a * b,
  ],
  [
    "simplify cosh^2-sinh^2",
    sub(square(["Cosh", x]), square(["Sinh", x])),
    () => 1,
  ],
  [
    "simplify (x^2+2x+1)/(x+1)",
    div(add(square(x), mul(2, x), 1), add(x, 1)),
    ({ x }) => x + 1,
  ],
];
const namesIn = (f) =>
  typeof f === "string"
    ? [f]
    : Array.isArray(f)
      ? f.slice(1).flatMap(namesIn)
      : [];
function job(index, original, command, terms) {
  const domains = Object.fromEntries(
    [...new Set(namesIn(command))].sort().map((v) => [v, "real"]),
  );
  return {
    id: "B" + index,
    family: "B",
    index,
    operation: "b_algebra",
    original,
    source: { command, domains },
    ...(terms ? { terms } : {}),
  };
}
export const remainingBJobs = [
  ...expandInputs.map(([name, expr, n], i) =>
    job(i + 1, name, ["Expand", expr], n),
  ),
  ...simplifyInputs.map(([name, expr], i) =>
    job(i + 27, name, ["Simplify", expr]),
  ),
];

function terms(f) {
  return Array.isArray(f) && f[0] === "Add" ? f.slice(1).flatMap(terms) : [f];
}
// B_cas/problems.jl and lib/common.jl at 128388b. All modes use the same
// projected coordinates, numeric tolerances and structural MathJSON NTERMS.
const positivePoints = [
  { x: 0.31, y: 1.21, z: 0.83 },
  { x: 0.57, y: 0.44, z: 0.27 },
  { x: 1.23, y: 2.05, z: 1.61 },
];
const points = [
  { x: 0.37, a: 1.7, b: -0.6 },
  { x: -1.53, a: -0.8, b: 1.9 },
  { x: 2.11, a: 0.55, b: 0.9 },
];
function numeric(f, point) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return point[f];
  if (!Array.isArray(f)) return;
  const [h, ...args] = f,
    v = args.map((a) => numeric(a, point));
  if (!v.every(Number.isFinite)) return;
  const [l, r] = v;
  if (h === "Add") return v.reduce((a, b) => a + b, 0);
  if (h === "Multiply") return v.reduce((a, b) => a * b, 1);
  if (h === "Power") return l ** r;
  if (h === "Square") return l * l;
  if (h === "Subtract") return l - r;
  if (h === "Divide" || h === "Rational") return l / r;
  if (h === "Negate") return -l;
  const fn = {
    Sin: Math.sin,
    Cos: Math.cos,
    Tan: Math.tan,
    Cosh: Math.cosh,
    Sinh: Math.sinh,
    Exp: Math.exp,
    Ln: Math.log,
  }[h];
  if (fn) return fn(l);
}
export function judgeBOperation(job, raw) {
  const expanding = job.source.command[0] === "Expand";
  const ref = expanding
    ? (pt) => numeric(job.source.command[1], pt)
    : simplifyInputs[job.index - 27]?.[2];
  if (!ref) return "unverified";
  for (const pt of expanding ? positivePoints : points) {
    const received = numeric(raw, pt),
      expected = ref(pt);
    if (received === undefined) return "unverified";
    if (
      !Number.isFinite(received) ||
      Math.abs(received - expected) >
        1e-10 + 1e-8 * Math.max(Math.abs(received), Math.abs(expected))
    )
      return "wrong";
  }
  if (expanding)
    return terms(raw).length === job.terms ? "verified" : "unsolved";
  return "verified_numeric";
}
