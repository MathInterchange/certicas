import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { primitiveDomainCounterexample } from "./primitive-definedness.ts";

const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function is(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === h && f.length === n + 1;
}
function pair(f: Formula, h: string, a: Formula, b: Formula) {
  return (
    is(f, h, 2) &&
    ((same(f[1], a) && same(f[2], b)) || (same(f[1], b) && same(f[2], a)))
  );
}
export function slopeOf(
  base: Formula,
  parameters: readonly string[],
): Formula | undefined {
  if (base === "x") return 1;
  if (!is(base, "Add", 2)) return;
  for (const [offset, term] of [
    [base[1], base[2]],
    [base[2], base[1]],
  ]) {
    if (
      !(typeof offset === "number" && Number.isSafeInteger(offset)) &&
      !(typeof offset === "string" && parameters.includes(offset))
    )
      continue;
    if (term === "x") return 1;
    if (!is(term, "Multiply", 2)) continue;
    const slope =
      term[1] === "x" ? term[2] : term[2] === "x" ? term[1] : undefined;
    if (typeof slope === "string" && parameters.includes(slope)) return slope;
  }
}
export function affinePower(
  input: Formula,
  parameters: readonly string[],
  positiveBase?: Formula,
  integerParameters: readonly string[] = [],
) {
  if (!is(input, "Power", 2)) return;
  const base = input[1],
    m = input[2];
  if (typeof m !== "string" || !parameters.includes(m)) return;
  const derivative = slopeOf(base, parameters);
  if (derivative === undefined || derivative === m) return;
  const slope: Formula = derivative;
  if (positiveBase !== undefined && !same(positiveBase, base)) return;
  const positive = positiveBase !== undefined,
    integer = integerParameters.includes(m);
  const raised: Formula = ["Add", m, 1];
  const minusOne: Formula = ["Equal", m, -1],
    flat: Formula = ["Equal", slope, 0];
  const log: Formula = ["Ln", positive && !integer ? base : ["Abs", base]];
  const divisor: Formula = slope === 1 ? raised : ["Multiply", slope, raised];
  function value(): Formula {
    const numerator: Formula =
      positive || integer ? ["Power", base, raised] : ["Multiply", base, input];
    const regular: Formula = ["Divide", numerator, divisor];
    const nonflat: Formula = [
      "Which",
      minusOne,
      slope === 1 ? log : ["Divide", log, slope],
      "True",
      regular,
    ];
    return slope === 1
      ? nonflat
      : ["Which", flat, ["Multiply", "x", input], "True", nonflat];
  }
  function assess(candidate: Formula): Verdict {
    const witness = primitiveDomainCounterexample(
      input,
      candidate,
      parameters,
      positiveBase,
    );
    if (witness) return witness;
    const unresolved = (open: string[]): Verdict => ({
      status: "unchecked",
      reason:
        "Some branches of the derivative or its real domain remain unresolved",
      open,
    });
    const branches: string[] = [];
    let other = candidate;
    if (slope !== 1) {
      if (
        !is(other, "Which", 4) ||
        !same(other[1], flat) ||
        other[3] !== "True" ||
        !pair(other[2], "Multiply", "x", input)
      )
        return unresolved(["zero_slope_branch"]);
      // At slope zero the integrand is independent of x wherever it is defined.
      branches.push("slope = 0: derivative of x times a constant");
      other = other[4];
    }
    if (
      !is(other, "Which", 4) ||
      !same(other[1], minusOne) ||
      other[3] !== "True"
    )
      return unresolved(["minus_one_exponent_branch"]);
    const logarithm = other[2],
      argument =
        slope === 1
          ? logarithm
          : is(logarithm, "Divide", 2) && same(logarithm[2], slope)
            ? logarithm[1]
            : undefined;
    if (
      argument === undefined ||
      !is(argument, "Ln", 1) ||
      !(
        same(argument[1], ["Abs", base]) ||
        (positive && same(argument[1], base))
      )
    )
      return unresolved(["logarithm_definedness_and_chain_rule"]);
    branches.push(
      "m = -1 with nonzero slope: logarithmic derivative equals the reciprocal",
    );
    const regular = other[4];
    if (!is(regular, "Divide", 2)) return unresolved(["power_chain_rule"]);
    const retained = pair(regular[1], "Multiply", base, input);
    const shifted =
      is(regular[1], "Power", 2) &&
      same(regular[1][1], base) &&
      pair(regular[1][2], "Add", m, 1);
    if (!retained && !shifted) return unresolved(["power_chain_rule"]);
    const d = regular[2];
    if (
      !(slope === 1 ? pair(d, "Add", m, 1) : pair(d, "Multiply", slope, raised))
    )
      return unresolved(["power_rule_coefficient"]);
    // Derivative of the actual numerator gives (m+1)*slope*base^m.
    // Each factor being cancelled is nonzero by its enclosing branch.
    if (retained) {
      // Work in the affine coordinate u. Positive dilation never changes the
      // determination of the submitted u^m, even on a negative component.
      // For an admitted u=0, divide the proposed increment by h before
      // taking the limit. The limit is zero for m>0 and one for m=0.
      branches.push(
        "u > 0: ordinary product and chain rules",
        "u < 0 wherever the original power is real: positive dilation on the same determination",
        "u = 0 wherever admitted: the difference quotient has the limiting integrand value",
      );
      return {
        status: "proven",
        used: same(argument[1], base) ? ["positive-base"] : [],
        reason:
          "On either side of an affine zero, differentiating u times the original power by positive dilation gives (m+1) times that power in the u coordinate. At an admitted zero the difference quotient has the required limit. The logarithm and the stationary case are checked separately.",
        artifact: {
          branches,
          base,
          exponent: m,
          slope,
          retainedPower: input,
          dilation: { factorDomain: "positive real", degree: raised },
          constants: "one independent constant per component",
        },
      };
    }
    if (!positive && !integer)
      return unresolved(["real_power_domain_at_nonpositive_base"]);
    branches.push(
      "m distinct from -1 with nonzero slope: the numerator derivative contributes precisely the two denominator factors",
    );
    return {
      status: "proven",
      reason: integer
        ? "For nonnegative integer exponents, polynomial differentiation includes the zero of the affine base. For negative exponents the integrand excludes that zero. The reciprocal and power derivatives hold on each component, and the zero-slope branch integrates a constant."
        : "The parameter branches are exhaustive. On the declared positive base the logarithm and real power are differentiable. The chain rule gives the original integrand on each branch.",
      used: integer && !same(argument[1], base) ? [] : ["positive-base"],
      artifact: {
        branches,
        slope,
        exponent: m,
        base,
        variable: "x",
        ...(integer
          ? {
              exponentDomain: "Z",
              negativePowers: "exclude the zeros of the base",
              constants: "one independent constant per component",
            }
          : {}),
      },
    };
  }
  return { base, exponent: m, value, assess };
}
