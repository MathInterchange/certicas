// Moments of sin(Z log(bx)) and related entire functions, with a retained
// real monomial Z. Anchor at bx=1 on the same connected real half-line.
import type { Formula } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { coefficientX, expand } from "./polynomial-primitive.ts";
import { monomialDilation } from "./monomial-dilation.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const op = (h: string, a: Formula, b: Formula): Formula => [h, a, b];
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : op("Multiply", a, b);
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function factors(f: Formula): Formula[] {
  return typeof f === "object" && f[0] === "Multiply" && f.length === 3
    ? [...factors(f[1]), ...factors(f[2])]
    : [f];
}
export function logWaveMoments(input: Formula, params: readonly string[]) {
  if (params.some((p) => ["x", "PositiveInfinity", "True"].includes(p))) return;
  const ring = new SparseRing(["x", ...params], "lex");
  const isConstant = (f: Formula) =>
    expand(ring, f)?.terms.every(([e]) => e[0] === 0);
  function degree(f: Formula): Formula | undefined {
    if (f === "x") return 1;
    if (isConstant(f)) return 0;
    if (typeof f !== "object" || f.length !== 3) return;
    const a = degree(f[1]);
    if (a === undefined) return;
    if (f[0] === "Power" && isConstant(f[2])) return mul(a, f[2]);
    if (f[0] !== "Multiply") return;
    const b = degree(f[2]);
    return b === undefined
      ? undefined
      : a === 0
        ? b
        : b === 0
          ? a
          : op("Add", a, b);
  }
  const fs = factors(input),
    wave = fs.find(
      (f) =>
        typeof f === "object" &&
        f.length === 2 &&
        ["Sin", "Cos", "Sinh", "Cosh", "Exp"].includes(f[0]),
    );
  if (typeof wave !== "object") return;
  const phase = factors(wave[1]),
    log = phase.find(
      (f) => typeof f === "object" && f[0] === "Ln" && f.length === 2,
    );
  if (typeof log !== "object") return;
  const argument = log[1],
    phaseInput = wave[1];
  const arg = expand(ring, argument);
  if (!arg || !arg.terms.length || arg.terms.some(([e]) => e[0] !== 1)) return;
  const z = phase.filter((v) => v !== log).reduce(mul, 1 as Formula),
    n = degree(z);
  if (n === undefined) return;
  const rest = fs.filter((v) => v !== wave),
    s = rest.filter((v) => same(v, log)).length;
  const amplitude = rest.filter((v) => !same(v, log)).reduce(mul, 1 as Formula),
    m = degree(amplitude);
  if (m === undefined || s > 8) return;
  let j = "j";
  while (params.includes(j)) j += "j";
  const parity = wave[0] === "Sin" || wave[0] === "Sinh" ? 1 : 0;
  const k: Formula =
    wave[0] === "Exp" ? j : op("Add", op("Multiply", 2, j), parity);
  const sign = wave[0] === "Sin" || wave[0] === "Cos" ? -1 : 1;
  const order = op("Add", k, s + 1),
    delta = op("Add", op("Add", 1, m), op("Multiply", n, k));
  const coeff = op(
    "Divide",
    op("Multiply", op("Power", sign, j), [
      "Which",
      op("Equal", k, 0),
      1,
      "True",
      op("Power", wave[1], k),
    ]),
    ["Factorial", k],
  );
  const moment = op(
    "Divide",
    [
      "Hypergeometric1F1",
      1,
      op("Add", order, 1),
      ["Negate", op("Multiply", delta, log)],
    ],
    order,
  );
  const sum: Formula = [
    "Sum",
    op("Multiply", coeff, moment),
    ["Limits", j, 0, "PositiveInfinity"],
  ];
  const value: Formula = [
    "Which",
    op("Equal", log[1], 1),
    0,
    "True",
    mul(mul("x", amplitude), mul(s === 0 ? log : op("Power", log, s + 1), sum)),
  ];
  const premises = [
    {
      id: "log-positive",
      expression: mathExpression(op("Greater", log[1], 0)),
    },
  ];
  // For a positive integral phase degree and nonnegative weight degree the
  // endpoint at zero exists. Integration by parts terminates for every
  // integer logarithm power, giving a finite polynomial in L at each order.
  let endpoint: Formula | undefined;
  if (
    typeof n === "number" &&
    n >= 1 &&
    typeof m === "number" &&
    m >= 0 &&
    s > 0
  ) {
    let h = "h";
    while (params.includes(h) || h === j) h += "h";
    const degree = op("Add", k, s),
      left = op("Subtract", degree, h);
    const safePower = (base: Formula, degree: Formula): Formula => [
      "Which",
      op("Equal", degree, 0),
      1,
      "True",
      op("Power", base, degree),
    ];
    const coefficient = op(
      "Divide",
      op("Multiply", op("Power", sign, j), safePower(z, k)),
      ["Factorial", k],
    );
    const term = op(
      "Divide",
      op(
        "Multiply",
        op("Multiply", op("Power", -1, h), op("Binomial", degree, h)),
        op("Multiply", ["Factorial", h], safePower(log, left)),
      ),
      op("Power", delta, op("Add", h, 1)),
    );
    const inner: Formula = ["Sum", term, ["Limits", h, 0, degree]];
    endpoint = [
      "Which",
      op("Equal", "x", 0),
      0,
      "True",
      mul(mul("x", amplitude), [
        "Sum",
        op("Multiply", coefficient, inner),
        ["Limits", j, 0, "PositiveInfinity"],
      ]),
    ];
  }
  const expected = JSON.stringify(value),
    stable = endpoint && JSON.stringify(endpoint);
  function assess(v: Formula): Verdict {
    if (stable && JSON.stringify(v) === stable)
      return {
        status: "proven",
        used: ["log-positive"],
        reason:
          "Integrate from zero along positive dilations x v. At wave order k the moment of v^(m+nk)(L+ln v)^(k+s) is the submitted finite polynomial by integration by parts. Since n>0 and m≥0, v^n |ln v| ≤ 1/(e n) and the remaining log power is integrable. The factorial majorant allows termwise integration and the moving endpoint gives the source.",
        artifact: {
          phase: phaseInput,
          weightDilation: monomialDilation(amplitude, m!, params),
          phaseDilation: monomialDilation(z, n!, params),
          logPower: s,
          anchor: "zero approached on the source half-line",
          degree: delta,
        },
      };
    if (JSON.stringify(v) !== expected)
      return {
        status: "unchecked",
        open: ["anchored_logarithmic_moments"],
        reason:
          "The anchored logarithmic moment or its Taylor coefficients differ.",
      };
    return {
      status: "proven",
      used: ["log-positive"],
      reason:
        "Write L=ln(bx) and move along x exp((r−1)L), 0≤r≤1. Positive dilation preserves both original monomials. Each Taylor coefficient integrates r^(k+s) exp((1+m+nk)(r−1)L) to the submitted Kummer moment. On compact subintervals a fixed exponential in k divided by k! bounds the absolute terms. Differentiating the integral at its moving endpoint recovers the source, also at bx=1 and at zero moment degree.",
      artifact: {
        phase: phaseInput,
        weightDilation: monomialDilation(amplitude, m!, params),
        phaseDilation: monomialDilation(z, n!, params),
        logPower: s,
        anchor: op("Equal", argument, 1),
        logScale: coefficientX(arg!, 1).toJSON(),
      },
    };
  }
  return {
    method: stable
      ? "endpoint moments of logarithmic powers by integration by parts"
      : "anchored Kummer moments in the logarithmic coordinate",
    value: (): Formula => JSON.parse(stable || expected),
    premises,
    assess,
  };
}
