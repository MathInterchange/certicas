import { SparseRing, factor } from "../cas/factor.ts";
import { checkSparseFactorization } from "../cas/sparse-factor.ts";
import {
  one,
  parseCoefficient,
  times,
} from "../prototypes/polynomial-factorization/polynomial.ts";

const pow = (v, e) => ["Power", v, e],
  x = "x",
  y = "y";
const minusOne = (n) => ["Subtract", pow(x, n), 1];
const fixtures = [
  [minusOne(4), 3],
  [minusOne(8), 4],
  [minusOne(12), 6],
  [minusOne(16), 5],
  [["Subtract", ["Multiply", pow(x, 2), pow(y, 2)], 1], 2],
  [["Add", pow(x, 10), pow(x, 5), 1], 2],
  [
    [
      "Add",
      pow(x, 7),
      ["Negate", pow(x, 6)],
      ["Multiply", -4, pow(x, 5)],
      ["Multiply", 3, pow(x, 3)],
      ["Multiply", 5, pow(x, 2)],
      ["Multiply", 8, x],
      4,
    ],
    3,
  ],
  [["Subtract", pow(x, 6), pow(y, 6)], 4],
];
export const polynomialJobs = fixtures.map(([source, distinct], i) => ({
  id: "B" + (7 + i),
  family: "B",
  index: 7 + i,
  source,
  distinct,
}));

function polynomial(r, node) {
  if (typeof node === "number" || node?.num !== undefined)
    return r.constant(node.num ?? node);
  if (typeof node === "string") return r.generator(node);
  if (!Array.isArray(node)) throw Error("Unsupported MathJSON polynomial");
  const [head, ...args] = node,
    first = polynomial(r, args[0]);
  switch (head) {
    case "Power":
      return first.pow(args[1]);
    case "Square":
      return first.pow(2);
    case "Negate":
      return first.scale([-1n, 1n]);
    case "Subtract":
      return first.sub(polynomial(r, args[1]));
    case "Add":
      return args.slice(1).reduce((p, v) => p.add(polynomial(r, v)), first);
    case "Multiply":
      return args.slice(1).reduce((p, v) => p.mul(polynomial(r, v)), first);
    default:
      throw Error("Unsupported polynomial head " + head);
  }
}
function unpack(r, raw) {
  const pieces = [];
  let scalar = one;
  function visit(node, e = 1) {
    if (Array.isArray(node) && node[0] === "Multiply") {
      node.slice(1).forEach((v) => visit(v, e));
      return;
    }
    if (
      Array.isArray(node) &&
      node[0] === "Power" &&
      Number.isSafeInteger(node[2]) &&
      node[2] > 0
    ) {
      visit(node[1], e * node[2]);
      return;
    }
    const p = polynomial(r, node);
    if (p.terms.length === 1 && p.terms[0][0].every((k) => k === 0)) {
      const [n, d] = p.terms[0][1];
      scalar = times(scalar, [n ** BigInt(e), d ** BigInt(e)]);
    } else pieces.push({ factor: p, multiplicity: e });
  }
  visit(raw);
  return { scalar, pieces };
}
function ringFor(source) {
  const names = [
    ...new Set(
      source.flat(Infinity).filter((v) => v === "x" || v === "y" || v === "z"),
    ),
  ].sort();
  return new SparseRing(names, "grevlex");
}
export async function validateB(source, raw, receipt) {
  const r = ringFor(source);
  const { scalar, pieces } =
    receipt.engine === "checked-cas"
      ? {
          scalar: parseCoefficient(raw.unit),
          pieces: raw.factors.map(({ factor, multiplicity }) => ({
            factor: r.fromTerms(factor.terms),
            multiplicity,
          })),
        }
      : unpack(r, raw);
  return checkSparseFactorization(
    polynomial(r, source),
    scalar,
    pieces,
    raw,
    receipt,
  );
}

function numeric(p, point) {
  return p.terms.reduce(
    (sum, [v, [n, d]]) =>
      sum +
      (Number(n) / Number(d)) *
        v.reduce((a, e, i) => a * point[p.ring.variables[i]] ** e, 1),
    0,
  );
}
export async function evaluateB(request, createEngine, onAttempt) {
  const { source, mode, distinct } = request,
    r = ringFor(source),
    f = polynomial(r, source);
  let result;
  if (mode !== "compute-engine") {
    onAttempt({
      engine: "checked-cas",
      version: "0.1.0",
      command: "factor(" + JSON.stringify(f) + ")",
    });
    result = await factor(f);
  }
  if (
    mode === "compute-engine" ||
    (mode === "kernel-with-fallback" && result.trace.summary.status !== "valid")
  ) {
    if (result) process.send({ intermediate: result });
    const { engine, version } = createEngine(),
      op = engine.box(["Factor", source]);
    const receipt = {
      id: "compute-engine",
      engine: "Compute Engine",
      version,
      command: JSON.stringify(op.json),
      representation: "MathJSON",
      settings: { timeLimit: request.budgetMs },
    };
    onAttempt(receipt);
    const raw = op.evaluate().json;
    if (Array.isArray(raw) && raw[0] === "Factor")
      return { outcome: "unevaluated", raw, benchmarkVerdict: "unsolved" };
    result = await validateB(source, raw, receipt);
  }
  const fs = result.value.factors;
  let benchmarkVerdict =
    fs.length < distinct
      ? "unsolved"
      : fs.length > distinct
        ? "wrong"
        : "verified";
  if (benchmarkVerdict === "verified") {
    const [n, d] = parseCoefficient(result.value.unit);
    for (const point of request.points ?? [
      { x: 0.37, y: -1.21 },
      { x: -1.53, y: 0.44 },
      { x: 2.11, y: 1.05 },
    ]) {
      const actual = fs.reduce(
        (v, g) =>
          v * numeric(r.fromTerms(g.factor.terms), point) ** g.multiplicity,
        Number(n) / Number(d),
      );
      const expected = numeric(f, point);
      if (
        !Number.isFinite(actual) ||
        !Number.isFinite(expected) ||
        Math.abs(actual - expected) >
          1e-10 + 1e-8 * Math.max(Math.abs(expected), Math.abs(actual))
      )
        benchmarkVerdict = "wrong";
    }
  }
  return { outcome: "answer", benchmarkVerdict, ...result };
}
