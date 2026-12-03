import { nthRoot } from "../prototypes/integer-factorization/math.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";
import { realContext } from "./mathjson.ts";

export type SurdProblem = {
  operation: "pell_solution" | "periodic_sqrt";
  radicand: number;
};
export type SurdValue =
  | { x: string; y: string }
  | { head: number; period: number[] }
  | { prefix: number[] };
function root(d: number) {
  if (!Number.isSafeInteger(d) || d < 2 || d > 1000000)
    throw RangeError("Expected a nonsquare radicand between 2 and one million");
  const D = BigInt(d),
    h = nthRoot(D, 2);
  if (h * h === D) throw RangeError("A square has a finite continued fraction");
  return { D, h };
}
export function surdCommand(p: SurdProblem) {
  const d = p.radicand;
  if (p.operation === "periodic_sqrt")
    return ["ContinuedFraction", ["Sqrt", d]];
  return [
    "Solve",
    [
      "List",
      [
        "Equal",
        ["Subtract", ["Power", "x", 2], ["Multiply", d, ["Power", "y", 2]]],
        1,
      ],
      ["Greater", "x", 1],
      ["Greater", "y", 0],
    ],
    ["List", "x", "y"],
  ];
}
function digits(d: number) {
  const { D, h } = root(d);
  let m = 0n,
    q = 1n,
    a = h;
  const period: number[] = [];
  do {
    m = q * a - m;
    q = (D - m * m) / q;
    a = (h + m) / q;
    period.push(Number(a));
    if (period.length > 4096)
      throw RangeError("Square-root period exceeded the term budget");
  } while (m !== h || q !== 1n);
  return { head: Number(h), period };
}
function decimal(v: string) {
  return typeof v === "string" && /^-?(0|[1-9]\d*)$/.test(v);
}
function regularPeriod(a: number[]) {
  return a.length > 0 && a.every((v) => Number.isSafeInteger(v) && v >= 1);
}
function periodicVerdict(
  D: bigint,
  h: bigint,
  v: { head: number; period: number[] },
): Verdict {
  const { head, period } = v;
  if (period.length > 4096)
    return {
      status: "unchecked",
      reason: "The submitted period exceeds the fixed-point checker budget.",
      open: ["periodic_fixed_point"],
    };
  if (
    !Number.isSafeInteger(head) ||
    BigInt(head) !== h ||
    !regularPeriod(period)
  )
    return {
      status: "refuted",
      point: {},
      reason:
        "The submitted head or periodic digits violate the regular continued-fraction conditions.",
    };
  let A = 1n,
    B = 0n,
    C = 0n,
    E = 1n;
  for (const term of period) {
    const a = BigInt(term);
    [A, B, C, E] = [A * a + B, A, C * a + E, C];
  }
  // The positive tail is (sqrt(D)+h)/(D-h²). Its periodic Möbius
  // transformation has exactly one positive fixed point because B,C>0.
  const q = D - h * h;
  const constant = C * (D + h * h) + (E - A) * h * q - B * q * q,
    radical = 2n * C * h + (E - A) * q;
  const artifact = {
    matrix: [A, B, C, E].map(String),
    fixedPointResidual: [String(constant), String(radical)],
  };
  return constant === 0n && radical === 0n
    ? {
        status: "proven",
        reason:
          "The regular periodic tail has exactly one positive fixed point, and exact substitution of the quadratic surd gives zero.",
        artifact,
      }
    : {
        status: "refuted",
        point: {},
        reason:
          "The stated periodic tail fails its fixed-point identity in the quadratic field.",
        artifact,
      };
}
export async function checkSurd(
  p: SurdProblem,
  v: SurdValue,
  receipt: Receipt,
  raw: unknown = v,
) {
  const { D, h } = root(p.radicand);
  let verdict: Verdict, display: string;
  const pell = p.operation === "pell_solution";
  if (pell && "x" in v && decimal(v.x) && decimal(v.y)) {
    const x = BigInt(v.x),
      y = BigInt(v.y),
      residual = x * x - D * y * y - 1n;
    const artifact = {
      residual: String(residual),
      xGreaterThanOne: x > 1n,
      yPositive: y > 0n,
    };
    verdict =
      x > 1n && y > 0n && residual === 0n
        ? {
            status: "proven",
            reason:
              "Both coordinates satisfy the integer inequalities and the exact Pell residual vanishes.",
            artifact,
          }
        : {
            status: "refuted",
            point: {
              x: { numerator: v.x, denominator: "1" },
              y: { numerator: v.y, denominator: "1" },
            },
            reason:
              "The submitted pair violates an inequality or the equation.",
            artifact,
          };
    display = "(" + v.x + "," + v.y + ")";
  } else if (!pell && "period" in v) {
    verdict = periodicVerdict(D, h, v);
    display = "[" + v.head + ";\\overline{" + v.period.join(",") + "}]";
  } else if (!pell && "prefix" in v) {
    verdict = {
      status: "unchecked",
      reason:
        "The returned finite prefix supplies no periodic tail for the irrational square root.",
      open: ["identify_and_verify_periodic_tail"],
    };
    display = "[" + v.prefix.join(",") + "]";
  } else throw RangeError("Unexpected response to the quadratic-surd request");
  const { variables, dictionaries } = realContext(
    pell ? ["x", "y"] : [],
    pell ? ["x", "y"] : [],
  );
  const text = pell
    ? "x^2-" + D + "y^2=1,\\quad x>1,\\;y>0"
    : "\\operatorname{CF}_{\\mathrm{periodic}}(\\sqrt{" + D + "})";
  const trace = await makeTrace(
    { latex: text, source: { syntax: "json", text: JSON.stringify(p) } },
    { latex: display, source: { syntax: "json", text: JSON.stringify(v) } },
    raw,
    receipt,
    p.operation,
    pell ? "satisfies_constraints" : "defined_and_equal",
    verdict,
    pell ? "exact substitution" : "quadratic-surd fixed point",
    variables,
    dictionaries,
  );
  return { value: v, trace };
}
export async function solveSurd(p: SurdProblem) {
  const { head, period } = digits(p.radicand);
  let v: SurdValue = { head, period };
  if (p.operation === "pell_solution") {
    let numerator = 1n,
      denominator = 0n,
      prevN = 0n,
      prevD = 1n;
    const length = period.length * (period.length % 2 === 0 ? 1 : 2);
    for (let j = 0; j < length; j++) {
      const a = BigInt(j === 0 ? head : period[(j - 1) % period.length]);
      [numerator, prevN] = [a * numerator + prevN, numerator];
      [denominator, prevD] = [a * denominator + prevD, denominator];
    }
    v = { x: String(numerator), y: String(denominator) };
  }
  return checkSurd(p, v, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    representation: "exact integers",
    command: JSON.stringify(p),
  });
}
