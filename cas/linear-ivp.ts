import {
  read,
  derivative,
  signs,
  Unsupported,
} from "../prototypes/guided-integration/expressions.ts";
import {
  checkEqual,
  enclosure,
} from "../prototypes/guided-integration/check.ts";
import {
  parseCoefficient,
  format,
  plus,
  rational,
  times,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { SparseRing } from "./sparse.ts";
import { polynomialFormula } from "./polynomial-primitive.ts";
import { literal, type Formula } from "./logarithmic.ts";
import { latex, mathExpression, realContext } from "./mathjson.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";

export type LinearIVP = {
  variable: string;
  dependent: string;
  coefficient: readonly (string | number)[];
  initialAt: number;
  initialValue: string | number;
};
export function linearIVPInput(p: LinearIVP) {
  const { variable: t, dependent: y } = p;
  if (
    typeof t !== "string" ||
    typeof y !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(t) ||
    !/^[a-z][a-z0-9]*$/.test(y) ||
    t === y ||
    !Number.isSafeInteger(p.initialAt) ||
    !Array.isArray(p.coefficient) ||
    !p.coefficient.length ||
    p.coefficient.length > 12
  )
    throw RangeError(
      "Expected a first-order scalar IVP with rational polynomial coefficient, distinct names and an integer initial point",
    );
  const R = new SparseRing([t], "lex");
  const a = R.fromTerms(p.coefficient.map((c, i) => [[i], c]));
  const coefficient = polynomialFormula(a);
  const datum = parseCoefficient(p.initialValue),
    initial = literal(datum);
  if (coefficient === undefined || initial === undefined)
    throw RangeError("IVP exceeds expression budget");
  const yt: Formula = [y, t];
  const command: Formula = [
    "DSolve",
    [
      "List",
      ["Equal", ["D", yt, t], ["Multiply", coefficient, yt]],
      ["Equal", [y, p.initialAt], initial],
    ],
    y,
    t,
  ];
  return { R, a, coefficient, datum, initial, command };
}
export async function checkLinearIVP(
  p: LinearIVP,
  value: Formula,
  receipt: Receipt,
  raw: unknown = value,
) {
  const { coefficient, datum, initial, command } = linearIVPInput(p);
  const t = p.variable,
    y = p.dependent;
  const obligations: Record<
    string,
    { status: Verdict["status"]; detail?: string }
  > = {
    regularity: { status: "unchecked" },
    residual: { status: "unchecked" },
    initial_value: { status: "unchecked" },
    uniqueness: {
      status: "proven",
      detail:
        "The real polynomial coefficient is continuous. Multiplication by the nonvanishing integrating factor makes the difference of any two solutions constant.",
    },
  };
  let witness: Verdict["point"];
  try {
    if (JSON.stringify(value).includes('"C"'))
      throw new Unsupported("An undeclared integration constant remains");
    const candidate = read(value, t);
    signs(candidate);
    obligations.regularity = { status: "proven" };
    const check = checkEqual(
      derivative(candidate, t),
      ["Multiply", read(coefficient, t), candidate],
      t,
    );
    obligations.residual = { status: check.status, detail: check.reason };
    if (check.status === "refuted")
      witness = {
        [t]: { numerator: String(check.point[t]), denominator: "1" },
      };
    const at = enclosure(candidate, { [t]: p.initialAt });
    if (at) {
      const compare = (v: readonly [bigint, bigint]) =>
        v[0] * datum[1] - datum[0] * v[1];
      const lo = compare(at[0]),
        hi = compare(at[1]);
      if (lo === 0n && hi === 0n)
        obligations.initial_value = { status: "proven", detail: format(datum) };
      else if (lo > 0n || hi < 0n) {
        obligations.initial_value = {
          status: "refuted",
          detail:
            "The candidate at the initial point lies outside the prescribed value.",
        };
        witness = { [t]: { numerator: String(p.initialAt), denominator: "1" } };
      }
    }
  } catch (e) {
    if (!(e instanceof Unsupported)) throw e;
  }
  const open = Object.keys(obligations).filter(
    (k) => obligations[k].status === "unchecked",
  );
  const verdict: Verdict = witness
    ? {
        status: "refuted",
        point: witness,
        reason:
          "The candidate fails the stated differential equation or initial condition at the recorded point.",
      }
    : open.length
      ? {
          status: "unchecked",
          open,
          reason: "The candidate has unresolved IVP obligations.",
        }
      : {
          status: "proven",
          reason:
            "The real differentiable candidate solves the differential equation and satisfies the given initial value. The integrating factor establishes uniqueness on the real line.",
        };
  if (open.length) verdict.open = open;
  verdict.artifact = { obligations };
  const { variables, dictionaries } = realContext([t]);
  const trace = await makeTrace(
    {
      latex:
        y +
        "'(" +
        t +
        ")=" +
        latex(coefficient) +
        "\\," +
        y +
        "(" +
        t +
        "),\\quad " +
        y +
        "(" +
        p.initialAt +
        ")=" +
        latex(initial),
      source: { syntax: "MathJSON", text: JSON.stringify(command) },
    },
    mathExpression(value),
    raw,
    receipt,
    "solve_ivp",
    "unique_initial_value_solution",
    verdict,
    "differentiate the candidate and check the initial value",
    variables,
    dictionaries,
    t,
  );
  trace.steps[0].description = {
    kind: "differential_equation.linear_ivp",
    params: { obligations },
  };
  return { value, trace };
}
export async function solveLinearIVP(p: LinearIVP) {
  const { R, a, initial } = linearIVPInput(p);
  let constant = zero;
  const terms = a.terms.map(([[i], c]) => {
    const q = times(c, rational(1n, BigInt(i + 1)));
    constant = plus(
      constant,
      times(q, [BigInt(p.initialAt) ** BigInt(i + 1), 1n]),
    );
    return [[i + 1], format(q)] as const;
  });
  const exponent = polynomialFormula(
    R.fromTerms(terms).sub(R.constant(format(constant))),
  );
  if (exponent === undefined)
    throw RangeError("Integrated coefficient exceeds the expression budget");
  const exponential: Formula = ["Exp", exponent];
  const value: Formula =
    initial === 0 || exponent === 0
      ? initial
      : initial === 1
        ? exponential
        : ["Multiply", initial, exponential];
  return checkLinearIVP(p, value, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    representation: "polynomial coefficient IVP",
    command: "solveLinearIVP(" + JSON.stringify(p) + ")",
  });
}
