import {
  QQ,
  polynomialRing,
  quadraticExtension,
  factor,
} from "../cas/factor.ts";
import { quadraticFieldSquareRoot } from "../prototypes/polynomial-factorization/extensions.ts";
import { makeTrace } from "../cas/trace.ts";
import { mathExpression, realContext } from "../cas/mathjson.ts";
import { parseCoefficient } from "../prototypes/polynomial-factorization/polynomial.ts";
export const extensionJob = {
  family: "E",
  id: "E52",
  index: 52,
  operation: "factor_quadratic_field",
  source: { variable: "x", radicand: 2, coefficients: [1, 0, 0, 0, 1] },
};
function problem(source) {
  const [, t] = polynomialRing(QQ, "t"),
    [K, s] = quadraticExtension(t.pow(2).sub(source.radicand), "s");
  const [R, x] = polynomialRing(K, source.variable),
    f = R.fromCoefficients(source.coefficients);
  const radical = ["Sqrt", source.radicand];
  const literal = (c) => {
    const [n, d] = String(c).split("/").map(Number);
    if (
      !Number.isSafeInteger(n) ||
      (d !== undefined && !Number.isSafeInteger(d))
    )
      throw RangeError("coefficient outside the MathJSON adapter budget");
    return d === undefined ? n : ["Divide", n, d];
  };
  const scalar = (c) =>
    Array.isArray(c)
      ? ["Add", literal(c[0]), ["Multiply", literal(c[1]), radical]]
      : literal(c);
  function expression(coefficients) {
    return coefficients.reduceRight(
      (acc, c) =>
        acc === 0
          ? scalar(c)
          : ["Add", scalar(c), ["Multiply", source.variable, acc]],
      0,
    );
  }
  function parse(expr) {
    if (Number.isSafeInteger(expr)) return R.constant(expr);
    if (expr === source.variable) return x;
    if (JSON.stringify(expr) === JSON.stringify(radical)) return R.constant(s);
    if (!Array.isArray(expr))
      throw Error("unrecognized quadratic-field expression");
    const [op, ...args] = expr;
    const a = parse(args[0]);
    if (
      op === "Power" &&
      args.length === 2 &&
      Number.isSafeInteger(args[1]) &&
      args[1] >= 1
    )
      return a.pow(args[1]);
    if (op === "Square" && args.length === 1) return a.pow(2);
    if (op === "Negate" && args.length === 1) return a.mul(-1);
    if (
      (op === "Rational" || op === "Divide") &&
      args.length === 2 &&
      Number.isSafeInteger(args[1]) &&
      args[1] !== 0
    )
      return a.mul(K.element(1).div(args[1]));
    if (op === "Subtract" && args.length === 2) return a.sub(parse(args[1]));
    if (op === "Add" || op === "Multiply")
      return args
        .slice(1)
        .reduce(
          (p, v) => (op === "Add" ? p.add(parse(v)) : p.mul(parse(v))),
          a,
        );
    throw Error("unrecognized quadratic-field operation");
  }
  function unpack(raw) {
    let unit = K.element(1);
    const factors = [];
    function visit(part, m = 1) {
      if (Array.isArray(part) && part[0] === "Multiply") {
        part.slice(1).forEach((v) => visit(v, m));
        return;
      }
      if (
        Array.isArray(part) &&
        part[0] === "Power" &&
        part.length === 3 &&
        Number.isSafeInteger(part[2]) &&
        part[2] > 0
      ) {
        visit(part[1], m * part[2]);
        return;
      }
      const g = parse(part),
        cs = g.coefficients;
      if (cs.length === 1) unit = unit.mul(g.pow(m).coefficients[0]);
      else factors.push({ coefficients: cs, multiplicity: m });
    }
    visit(raw);
    return { unit: unit.toJSON(), factors };
  }
  return { K, R, f, expression, scalar, radical, unpack };
}
export async function extensionResult(source, raw, receipt) {
  const { K, R, f, expression, scalar, unpack } = problem(source);
  const value = receipt.engine === "checked-cas" ? raw : unpack(raw);
  let product = R.constant(value.unit);
  const guards = [],
    signatures = new Set();
  for (const item of value.factors) {
    const g = R.fromCoefficients(item.coefficients);
    if (!Number.isSafeInteger(item.multiplicity) || item.multiplicity < 1)
      throw RangeError("invalid factor multiplicity");
    product = product.mul(g.pow(item.multiplicity));
    const cs = g.coefficients.map((c) => K.element(c));
    const lead = cs.at(-1),
      monic = cs.map((c) => c.div(lead));
    const key = JSON.stringify(monic.map((c) => c.toJSON()));
    if (signatures.has(key)) guards.push("distinct_monic_factors");
    signatures.add(key);
    if (cs.length === 2) continue;
    if (
      cs.length === 3 &&
      !quadraticFieldSquareRoot(monic[1].mul(monic[1]).sub(monic[0].mul(4)))
    )
      continue;
    guards.push("irreducibility_" + signatures.size);
  }
  let verdict;
  const diff = product.sub(f);
  if (!product.equals(f)) {
    for (let i = 0; i < diff.coefficients.length; i++) {
      const v = diff.coefficients.reduceRight(
        (a, c) => a.mul(i).add(c),
        K.element(0),
      );
      if (!v.equals(0)) {
        verdict = {
          status: "refuted",
          reason:
            "The reconstructed product differs at an exact rational input.",
          point: {
            [source.variable]: { numerator: String(i), denominator: "1" },
          },
          artifact: { residual: v.toJSON() },
        };
        break;
      }
    }
  } else if (guards.length)
    verdict = {
      status: "unchecked",
      reason:
        "The product is exact. A factor or its grouping still needs verification.",
      open: [...new Set(guards)],
    };
  else
    verdict = {
      status: "proven",
      reason:
        "The product in the power basis recovers the input exactly. Each factor is linear or a quadratic with a nonsquare discriminant in the declared field.",
      artifact: { field: R.description(), factors: value.factors },
    };
  if (!verdict) throw Error("missing product witness");
  const asProduct = value.factors.reduce(
    (p, f) => [
      "Multiply",
      p,
      ["Power", expression(f.coefficients), f.multiplicity],
    ],
    scalar(value.unit),
  );
  const { variables, dictionaries } = realContext([source.variable]);
  const trace = await makeTrace(
    {
      ...mathExpression(expression(source.coefficients)),
      source: {
        syntax: "quadratic-field-polynomial-json",
        text: JSON.stringify(source),
      },
    },
    mathExpression(asProduct),
    raw,
    receipt,
    "factor",
    "complete_irreducible_factorization",
    verdict,
    "exact product and discriminants in the declared quadratic field",
    variables,
    dictionaries,
  );
  return { value, trace };
}
export async function evaluateExtension(request, createEngine, onAttempt) {
  const { source, mode, budgetMs } = request;
  const p = problem(source);
  let result;
  if (mode !== "compute-engine") {
    const receipt = {
      id: "kernel",
      engine: "checked-cas",
      version: "0.1.0",
      command: "factor(" + JSON.stringify(p.f) + ")",
      representation: "power basis",
    };
    onAttempt(receipt);
    const proposal = await factor(p.f);
    result = await extensionResult(
      source,
      {
        unit: proposal.value.unit,
        factors: proposal.value.factors.map((g) => ({
          coefficients: g.factor.coefficients,
          multiplicity: g.multiplicity,
        })),
      },
      receipt,
    );
  }
  if (
    mode === "compute-engine" ||
    (mode === "kernel-with-fallback" && result.trace.summary.status !== "valid")
  ) {
    if (result) process.send({ intermediate: result });
    const { engine, version } = createEngine(),
      command = engine.box([
        "Factor",
        p.expression(source.coefficients),
        source.variable,
        p.radical,
      ]);
    const receipt = {
      id: "compute-engine",
      engine: "Compute Engine",
      version,
      command: JSON.stringify(command.json),
      representation: "MathJSON",
      settings: { timeLimit: budgetMs },
    };
    onAttempt(receipt);
    const answer = command.evaluate(),
      raw = answer.json;
    if (answer.has("Factor") || answer.has("Error"))
      return { outcome: "unevaluated", benchmarkVerdict: "unsolved", raw };
    result = await extensionResult(source, raw, receipt);
  }
  const number = (c) => {
    const [n, d] = parseCoefficient(c);
    return Number(n) / Number(d);
  };
  const numeric = (c) =>
    Array.isArray(c)
      ? number(c[0]) + Math.sqrt(source.radicand) * number(c[1])
      : number(c);
  const evalAt = (cs) => cs.reduceRight((v, c) => 0.7 * v + numeric(c), 0);
  const expected = evalAt(source.coefficients),
    fs = result.value.factors;
  const actual = fs.reduce(
    (p, g) => p * evalAt(g.coefficients) ** g.multiplicity,
    numeric(result.value.unit),
  );
  const verdict =
    fs.length < 2
      ? "unsolved"
      : fs.length !== 2 ||
          !Number.isFinite(actual) ||
          Math.abs(actual - expected) >
            1e-10 + 1e-8 * Math.max(Math.abs(actual), Math.abs(expected))
        ? "wrong"
        : "verified";
  return { outcome: "answer", benchmarkVerdict: verdict, ...result };
}
