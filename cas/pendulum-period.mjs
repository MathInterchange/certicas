// The complete elliptic integral K uses the parameter m, not the modulus.
const same = (x, y) => JSON.stringify(x) === JSON.stringify(y);
export function pendulumPeriod(source) {
  const query = source?.command;
  const convergence =
    Array.isArray(query) &&
    query.length === 2 &&
    query[0] === "FiniteRealIntegralExists";
  const integral = convergence ? query[1] : query;
  const interval = integral?.[2];
  if (
    !Array.isArray(interval) ||
    interval.length !== 4 ||
    interval[0] !== "Tuple" ||
    interval[2] !== 0
  )
    return;
  const [, x, , a] = interval;
  if (
    typeof x !== "string" ||
    typeof a !== "string" ||
    x === a ||
    ![x, a].every((v) => /^[a-z][a-z0-9_]*$/.test(v))
  )
    return;
  const command = [
    "Integrate",
    ["Divide", 1, ["Sqrt", ["Subtract", ["Cos", x], ["Cos", a]]]],
    interval,
  ];
  if (
    !same(command, integral) ||
    source.domains?.[a] !== "real" ||
    Object.keys(source.domains).some((v) => v !== a && v !== x) ||
    (source.domains[x] && source.domains[x] !== "real") ||
    !Array.isArray(source.premises)
  )
    return;
  const positive = ["Greater", a, 0],
    guard = ["Less", a, "Pi"];
  const lo = source.premises.findIndex((p) => same(p, positive)),
    hi = source.premises.findIndex((p) => same(p, guard));
  const complement = ["GreaterEqual", a, "Pi"];
  if (convergence) {
    const outside = source.premises.findIndex((p) =>
      [complement, ["Equal", a, "Pi"], ["Greater", a, "Pi"]].some((g) =>
        same(p, g),
      ),
    );
    if (outside < 0 && lo < 0) return;
    const finite = outside < 0 && hi >= 0;
    const value = outside >= 0 ? "False" : finite ? "True" : guard;
    const indices = outside >= 0 ? [outside] : finite ? [lo, hi] : [lo];
    const argument = {
      below:
        "For 0<a<pi, cos(x)>cos(a) on [0,a). At a, cos(x)-cos(a) is asymptotic to sin(a)(a-x), giving an integrable inverse square root.",
      boundary:
        "At a=pi the left-hand integrand is asymptotic to sqrt(2)/(pi-x), whose integral diverges.",
      above:
        "For a>pi, if cos(a)>-1 the radicand is negative in a neighborhood of pi. If cos(a)=-1 then at pi it is asymptotic to (x-pi)^2/2, with divergent one-sided integrals.",
    };
    return {
      value,
      variable: x,
      relation: "equivalent",
      assess(candidate) {
        if (!same(candidate, value))
          return {
            status: "unchecked",
            reason:
              "The proposed convergence criterion has not been shown equivalent on the declared amplitude range.",
            open: ["finite_real_convergence_equivalence"],
          };
        return {
          status: "proven",
          used: indices
            .toSorted((a, b) => a - b)
            .map((i) => "premise-" + (i + 1)),
          reason:
            "The endpoint and interior singularities determine exactly when the real integrand has a finite integral.",
          artifact: argument,
        };
      },
    };
  }
  if (lo < 0) return;
  const m = ["Power", ["Sin", ["Divide", a, 2]], 2];
  const branch = ["Multiply", ["Sqrt", 2], ["EllipticK", m]];
  const value = hi < 0 ? ["ConditionalExpression", branch, guard] : branch;
  function assess(candidate) {
    if (hi < 0 && same(candidate, value)) {
      const convergence = pendulumPeriod({
        ...source,
        command: ["FiniteRealIntegralExists", integral],
      });
      const finite = pendulumPeriod({
        ...source,
        premises: [...source.premises, guard],
      });
      const domain = convergence?.assess(guard),
        evaluated = finite?.assess(candidate[1]);
      if (domain?.status === "proven" && evaluated?.status === "proven")
        return {
          status: "proven",
          used: ["premise-" + (lo + 1)],
          reason:
            "The submitted condition describes exactly the amplitudes where the real integral exists and is finite. On that domain the change of variable gives the submitted elliptic value.",
          artifact: {
            finiteRealDomain: guard,
            convergence: domain.artifact,
            valueOnDomain: evaluated.artifact,
          },
        };
    }
    if (hi < 0 || !same(candidate, branch))
      return {
        status: "unchecked",
        reason:
          hi < 0
            ? "Positive amplitude alone does not give a finite real integral. The upper bound must lie below the first unstable equilibrium."
            : "The submitted value has not been identified with the complete elliptic integral in the parameter convention.",
        open: hi < 0 ? ["amplitude_below_pi"] : ["elliptic_integral_identity"],
      };
    return {
      status: "proven",
      used: [lo, hi].sort((a, b) => a - b).map((i) => "premise-" + (i + 1)),
      reason:
        "The substitution sin(x/2)=sin(a/2) sin(u) is increasing from zero to pi/2 on the specified interval. Its differential and the positive square-root branch give sqrt(2) times K(m).",
      artifact: {
        parameter: m,
        convention:
          "K(m) is the integral from 0 to pi/2 of (1-m sin² u)^(-1/2).",
        lowerEndpoint: "1-cos(a)>0 at x=0.",
        upperEndpoint:
          "The radicand has a simple zero with positive leading coefficient sin(a) in a-x, hence the one-sided inverse square root is integrable.",
      },
    };
  }
  return {
    value,
    variable: x,
    assess,
    ...(hi < 0
      ? {
          restriction: {
            guard,
            branch,
            complement,
            convergenceQuery: ["FiniteRealIntegralExists", integral],
          },
        }
      : {}),
  };
}
