import { printComponent } from "./component-reference.mjs";
import { printAffineReference } from "./affine-reference.mjs";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { join } from "node:path";
import { parse } from "../prototypes/guided-integration/notation.ts";

import { pin } from "./scoreboard.mjs";
export const f25 = {
  id: "F25",
  index: 25,
  family: "F",
  operation: "integrate",
  original: "x*cos(2*x)",
  source: parse("x*cos(2*x)", "x"),
};
const f16source = "(1-x^3+x^4-x^5+x^6)*exp(x)";
export const referenceJobs = [
  {
    id: "F16",
    index: 16,
    family: "F",
    operation: "integrate",
    original: f16source,
    source: parse(f16source, "x"),
  },
  f25,
  ...[
    [27, "(-cos(x)+sin(x))/(cos(x)+sin(x))"],
    [37, "(9*exp(2+x)*exp(exp(2+x))+36)/(exp(exp(2+x))+4*x-24)"],
    [28, "(-5+2*x)/(-2+3*x^2)"],
    [40, "(a+b*x)^7*(c+d*x)^7", ["a", "b", "c", "d"]],
    [75, "x^2*(a+b*x^2)^2*(A+B*x+C*x^2+D*x^3)", ["a", "b", "A", "B", "C", "D"]],
    [110, "(3-x+2*x^2)^2*(2+3*x+5*x^2)^3"],
    [
      127,
      "(a+b*x^2+c*x^4)*(d+e*x+f*x^2+g*x^3+h*x^4)",
      ["a", "b", "c", "d", "e", "f", "g", "h"],
    ],
    [44, "(2+3*x)^8/((1-2*x)^3*(3+5*x)^2)"],
    [155, "(-3+5*x+6*x^2)/(-3*x+2*x^2+x^3)"],
    [156, "(4+3*x^2+2*x^3)/(1+x)^4"],
  ].map(([index, original, parameters]) => ({
    id: "F" + index,
    index,
    family: "F",
    operation: "integrate",
    original,
    parameters,
    source: parse(original, ["x", ...(parameters ?? [])]),
  })),
  ...[
    [5, "integration.constant", "a", ["a"]],
    [6, "integration.constant_times_linear", "(a*(b+(c*x)))", ["a", "b", "c"]],
    [
      167,
      "integration.constant_times_linear_nondegenerate",
      "(a*(b+(c*x)))",
      ["a", "b", "c"],
    ],
  ].map(([index, rule, original, parameters]) => ({
    index,
    rule,
    original,
    parameters,
    source: parse(original, ["x", ...parameters]),
    family: "H",
    id: "H" + index,
    operation: "integrate",
  })),
  {
    id: "H1",
    index: 1,
    family: "H",
    operation: "integrate",
    rule: "integration.reciprocal",
    original: "(1*(x)^((-1)))",
    source: ["Multiply", 1, ["Power", "x", -1]],
  },
];
// Serialize candidate MathJSON without simplifying it or changing branches.
function containsHead(f, head, order) {
  return (
    Array.isArray(f) &&
    ((f[0] === head && (order === undefined || f[1] === order)) ||
      f.slice(1).some((v) => containsHead(v, head, order)))
  );
}
function complexGaussParameters(f) {
  if (!Array.isArray(f)) return false;
  if (f[0] === "Hypergeometric2F1")
    return f.slice(1, 4).flat(Infinity).includes("ImaginaryUnit");
  return f.slice(1).some(complexGaussParameters);
}
export function printCandidate(f, parameters = []) {
  if (complexGaussParameters(f))
    return "MomentExpression(" + JSON.stringify(f) + ")";
  if (
    (containsHead(f, "PolyLog") &&
      containsHead(f, "Exp") &&
      (containsHead(f, "Arctan") || containsHead(f, "Arctanh"))) ||
    (containsHead(f, "Sum") &&
      ((containsHead(f, "Hypergeometric1F1") && containsHead(f, "Binomial")) ||
        (containsHead(f, "Exp") &&
          containsHead(f, "Binomial") &&
          containsHead(f, "Which")) ||
        (containsHead(f, "PolyLog") && containsHead(f, "Factorial")))) ||
    (containsHead(f, "LauricellaFD") &&
      !containsHead(f, "Apply") &&
      (!containsHead(f, "Which") ||
        (f[0] === "Which" &&
          containsHead(f[2], "LauricellaFD") &&
          containsHead(f[4], "LauricellaFD") &&
          !containsHead(f, "RealDefined")))) ||
    [
      "RootSum",
      "EllipticF",
      "EllipticE",
      "Polygamma",
      "HypergeometricPFQ",
      "PolynomialLauricellaMoment",
      "LauricellaParameterDerivative",
      "TriangularHolonomicPrimitive",
      "HarmonicPolylog",
      "LerchPhi",
      "Floor",
      "Ein",
      "LogarithmicIntegral",
      "LambertW",
      "Digamma",
      "HurwitzZeta",
      "QuotientTaylorSeries",
      "HurwitzPolePrimitive",
      "ExpIntegralE",
    ].some((h) => containsHead(f, h)) ||
    containsHead(f, "ConfluentEulerMoment") ||
    containsHead(f, "BinomialKummerMoment") ||
    containsHead(f, "Gamma") ||
    containsHead(f, "LowerGamma")
  )
    return "MomentExpression(" + JSON.stringify(f) + ")";
  if (containsHead(f, "PolyLog", 3))
    return "PolylogExpression(" + JSON.stringify(f) + ")";
  if (containsHead(f, "LaurentPoleSum"))
    return "PoleExpression(" + JSON.stringify(f) + ")";
  const printed = printArithmetic(f, parameters);
  if (
    !printed &&
    containsHead(f, "Hypergeometric1F1") &&
    containsHead(f, "Exp")
  )
    return "MomentExpression(" + JSON.stringify(f) + ")";
  return printed;
}
function printArithmetic(f, parameters = []) {
  const wave = (v) =>
    (v?.[0] === "TaylorTransport" && [8, 9].includes(v.length)) ||
    (v?.[0] === "Apply" &&
      v[1]?.[0] === "Function" &&
      v[1][1]?.[0] === "TaylorTransport");
  if (
    wave(f) ||
    (f?.[0] === "Which" && f[3] === "True" && wave(f[2]) && wave(f[4]))
  )
    return "TaylorTransport(" + JSON.stringify(f) + ")";
  const component = printComponent(f);
  if (component) return component;
  const affine = printAffineReference(f, parameters);
  if (affine) return affine;
  if (f === "ImaginaryUnit") return "im";
  if (f === "Pi") return "pi";
  if (f === "ExponentialE") return "exp(1)";
  if (Number.isSafeInteger(f) || f === "x" || parameters.includes(f))
    return String(f);
  if (!Array.isArray(f)) return;
  if (
    f[0] === "Which" &&
    f.length === 5 &&
    f[3] === "True" &&
    Array.isArray(f[1]) &&
    ["Equal", "Greater"].includes(f[1][0]) &&
    f[1].length === 3
  ) {
    const parts = [f[1][1], f[1][2], f[2], f[4]].map((x) =>
      printArithmetic(x, parameters),
    );
    if (parts.includes(undefined)) return;
    return (
      "((" +
      parts[0] +
      (f[1][0] === "Equal" ? "==" : ">") +
      parts[1] +
      ") ? " +
      parts[2] +
      " : " +
      parts[3] +
      ")"
    );
  }
  if (
    ["AlgebraicLogSum", "ComplexLogSum", "RealPoleLogSum"].includes(f[0]) &&
    f.length === 4
  ) {
    const [p, w] = f.slice(1, 3);
    if (
      ![p, w].every(
        (v) =>
          Array.isArray(v) &&
          v[0] === "List" &&
          v.length >= 2 &&
          v.length <= 18,
      )
    )
      return;
    const coeffs = [...p.slice(1), ...w.slice(1)].map((q) =>
      printArithmetic(q),
    );
    if (coeffs.some((q) => q === undefined)) return;
    const coordinate = printArithmetic(f[3], parameters);
    if (coordinate === undefined) return;
    return (
      f[0] +
      "(" +
      coordinate +
      "," +
      (p.length - 2) +
      "," +
      coeffs.join(",") +
      ")"
    );
  }
  const [op, ...args] = f,
    v = args.map((arg) => printArithmetic(arg, parameters));
  if (v.some((x) => x === undefined)) return;
  if (op === "Hypergeometric2F1" && v.length === 4)
    return "Hypergeometric2F1(" + v.join(",") + ")";
  if (op === "Hypergeometric1F2" && v.length === 4)
    return "Hypergeometric1F2(" + v.join(",") + ")";
  if (op === "AppellF1" && v.length === 6)
    return "AppellF1(" + v.join(",") + ")";
  if (op === "PolyLog" && args.length === 2 && args[0] === 2)
    return "candidate_dilog(" + v[1] + ")";
  const fn = {
    Re: "real",
    Sin: "sin",
    SinIntegral: "Si",
    CosIntegral: "Ci",
    SinhIntegral: "Shi",
    CoshIntegral: "Chi",
    Cos: "cos",
    FresnelC: "FresnelC",
    FresnelS: "FresnelS",
    Sinh: "sinh",
    Cosh: "cosh",
    Erf: "erf",
    Erfi: "erfi",
    Erfc: "erfc",
    Exp: "exp",
    Arctan: "atan",
    Arctanh: "atanh",
    Arcsin: "asin",
    Arccos: "acos",
    Arcsinh: "asinh",
    Arccosh: "acosh",
    ExpIntegralEi: "Ei",
    Tan: "tan",
    Cot: "cot",
    Tanh: "tanh",
    Coth: "coth",
    Csch: "csch",
    Sech: "sech",
    Csc: "csc",
    Sec: "sec",
    Ln: "log",
    Abs: "abs",
    Sqrt: "sqrt",
  };
  const signedOperand = (s) => (s.startsWith("-") ? "(" + s + ")" : s);
  if (op === "Negate" && v.length === 1)
    return "(-" + signedOperand(v[0]) + ")";
  if (Object.hasOwn(fn, op) && v.length === 1) return fn[op] + "(" + v[0] + ")";
  const ops = {
    Add: "+",
    Subtract: "-",
    Multiply: "*",
    Divide: "/",
    Power: "^",
  };
  if (Object.hasOwn(ops, op) && v.length === 2)
    return (
      "(" +
      (op === "Power" ? signedOperand(v[0]) : v[0]) +
      ops[op] +
      signedOperand(v[1]) +
      ")"
    );
}
export function referenceSetup(job) {
  const checkout = process.env.BENCHMARK_CHECKOUT,
    executable = process.env.JULIA_BIN ?? "julia";
  if (!checkout)
    throw Error(
      "This family uses its pinned upstream verifier. Set BENCHMARK_CHECKOUT to its local Git checkout.",
    );
  const run = (args, options = {}) =>
    execFileSync(executable, args, {
      encoding: "utf8",
      timeout: 120000,
      ...options,
    }).trim();
  const version = run(["--version"]);
  if (job.family === "F") {
    const bytes = execFileSync(
      "git",
      ["-C", checkout, "show", pin + ":F_integration/sample.tsv"],
      { encoding: "utf8" },
    );
    const rows = bytes
      .trimEnd()
      .split("\n")
      .slice(1)
      .map((s) => s.split("\t"));
    const row = rows.find((r) => Number(r[0]) === job.index);
    if (row?.[3] !== job.original || row[4] !== "x")
      throw Error("Source translation differs from the pinned fixture");
  }
  // Fail before changing any records if this verifier environment was edited.
  for (const file of ["Project.toml", "Manifest.toml"]) {
    const path = "envs/subprocess/" + file;
    execFileSync("git", ["-C", checkout, "diff", "--quiet", pin, "--", path]);
  }
  const verifier =
    job.family === "E" || job.family === "D"
      ? job.family + " " + job.original
      : job.family + " check_integral";
  // Every mode still runs its own engine and checker. The pinned numerical
  // oracle is deterministic for the same case and submitted arithmetic text.
  const grades = new Map();
  return (result) => {
    if (result.outcome !== "answer") return result;
    const candidate = printCandidate(result.value, job.parameters);
    if (candidate === undefined)
      return {
        ...result,
        benchmarkVerdict: "unverified",
        benchmarkEvidence: {
          verifier,
          version,
          source: job.original,
          note: "Candidate outside the numerical adapter grammar",
        },
      };
    const previous = grades.get(candidate);
    if (previous) return { ...result, ...previous };
    let out;
    try {
      out = run([
        "--startup-file=no",
        "--project=" + join(checkout, "envs/subprocess"),
        fileURLToPath(new URL("./reference-integral.jl", import.meta.url)),
        checkout,
        pin,
        String(job.index),
        candidate,
        job.family,
        job.original,
        job.rule ?? "",
        job.operation ?? "integrate",
      ]);
    } catch (error) {
      if (error.code !== "ETIMEDOUT") throw error;
      out = "unverified\nNumerical verifier exceeded the 120000 ms budget";
    }
    const [status, ...note] = out.split("\n");
    if (
      ![
        "verified",
        "verified_numeric",
        "unsolved",
        "unverified",
        "wrong",
      ].includes(status)
    )
      throw Error("Unexpected verifier output: " + out);
    const grade = {
      benchmarkVerdict: status,
      benchmarkEvidence: {
        verifier,
        version,
        source: job.original,
        candidate,
        note: note.join("\n"),
      },
    };
    grades.set(candidate, grade);
    return { ...result, ...grade };
  };
}
