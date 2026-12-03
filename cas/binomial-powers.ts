import { binomialPoleMoment } from "./binomial-pole-moment.ts";
import { literalBinomialMoments } from "./binomial-moments.ts";
import { finiteBinomialSum } from "./binomial-finite-sum.ts";
// The real change of variable z=x^n reduces a pair of powered binomials to
// two Appell F1 moments. A distinct outer power gives noncontiguous indices.
import type { Formula } from "./logarithmic.ts";
import { momentExpression as expression } from "./moment-expression.ts";
import { realContext } from "./mathjson.ts";
import { makeTrace, type Receipt, type Verdict } from "./trace.ts";
import { SparseRing } from "./sparse.ts";
import {
  canonicalBinomialMoment,
  joinedBinomialMoment,
} from "./binomial-component.ts";
import { expand } from "./polynomial-primitive.ts";

const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b];
const div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const pow = (a: Formula, b: Formula): Formula => ["Power", a, b];
const neg = (a: Formula): Formula => ["Negate", a];
const same = (a: Formula, b: Formula) =>
  JSON.stringify(a) === JSON.stringify(b);
function node(
  f: Formula,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] {
  return Array.isArray(f) && f[0] === h && f.length === n + 1;
}
function factors(f: Formula): Formula[] {
  return node(f, "Multiply", 2) ? [...factors(f[1]), ...factors(f[2])] : [f];
}
function split(key: Formula, zero: Formula, regular: Formula): Formula {
  return ["Which", ["Equal", key, 0], zero, "True", regular];
}
function branches(v: Formula, key: Formula) {
  if (node(v, "Which", 4) && same(v[1], ["Equal", key, 0]) && v[3] === "True")
    return { zero: v[2], regular: v[4] };
}
type Guard = { id: string; condition: Formula };
const guard = (id: string, condition: Formula): Guard => ({ id, condition });
const positive = (id: string, f: Formula) => guard(id, ["Greater", f, 0]);

export function binomialPowerStudy(
  input: Formula,
  parameters: readonly string[],
) {
  const scalar = (f: Formula) =>
    Number.isSafeInteger(f) ||
    (typeof f === "string" && parameters.includes(f));
  function multiple(f: Formula) {
    if (!node(f, "Multiply", 2)) return;
    if (scalar(f[1])) return { scale: f[1], base: f[2] };
    if (scalar(f[2])) return { scale: f[2], base: f[1] };
  }
  function binomial(f: Formula) {
    if (!node(f, "Add", 2)) return;
    const c = scalar(f[1]) ? f[1] : f[2],
      term = scalar(f[1]) ? f[2] : f[1],
      t = multiple(term);
    if (
      !scalar(c) ||
      !t ||
      !node(t.base, "Power", 2) ||
      t.base[1] !== "x" ||
      !scalar(t.base[2])
    )
      return;
    return { constant: c, coefficient: t.scale, power: t.base, base: f };
  }
  const items = factors(input);
  if (items.length !== 3 && items.length !== 4) return;
  const weighted = items.find(
    (f) => node(f, "Power", 2) && multiple(f[1])?.base === "x" && scalar(f[2]),
  );
  const linear = items.find((f) => binomial(f) !== undefined);
  if (!linear || (weighted !== undefined && !node(weighted, "Power", 2)))
    return;
  const last = binomial(linear)!;
  const powered = items
    .filter((f) => f !== weighted && f !== linear)
    .map((f) => {
      if (!node(f, "Power", 2) || !scalar(f[2])) return;
      const base = binomial(f[1]);
      if (base) return { ...base, exponent: f[2] };
    });
  if (powered.length !== 2 || !powered[0] || !powered[1]) return;
  const [
    { constant: a, coefficient: b, exponent: p, base: A },
    { constant: c, coefficient: d, exponent: q, base: C },
  ] = [powered[0], powered[1]];
  const z = powered[0].power;
  if (!same(z, powered[1].power)) return;
  const outerExponent = last.power[2],
    contiguous = same(last.power, z);
  if (weighted && !contiguous) return;
  const { constant: e, coefficient: f } = last;
  const n = z[2],
    m = weighted ? weighted[2] : 0,
    mass = weighted ? add(m, 1) : 1,
    s = div(mass, n),
    s1 = contiguous ? add(s, 1) : div(add(mass, outerExponent), n);
  // u and v vanish at the lower end of the defining Appell moment.
  const u = div(neg(mul(b, z)), a),
    v = div(neg(mul(d, z)), c);
  const g = weighted ? multiple(weighted[1])!.scale : undefined;
  const scale = div(
    mul(g === undefined ? pow(a, p) : mul(pow(g, m), pow(a, p)), pow(c, q)),
    n,
  );
  function moment(k: Formula): Formula {
    return div(
      mul(pow(z, k), ["AppellF1", k, neg(p), neg(q), add(k, 1), u, v]),
      k,
    );
  }
  const constantBases = mul(pow(add(a, b), p), pow(add(c, d), q));
  const constants = mul(constantBases, add(e, f));
  const xWeight = weighted ? mul("x", weighted) : "x";
  const signedLog: Formula = ["Ln", ["Abs", "x"]];
  // If both inner coefficients vanish, x^n still carries its original
  // domain. Keep the two surviving monomials in their signed source form.
  const constantGuards =
    typeof b === "string" && typeof d === "string" && b !== d
      ? [
          guard("first-coefficient-zero", ["Equal", b, 0]),
          guard("second-coefficient-zero", ["Equal", d, 0]),
        ]
      : [];
  const degree = weighted ? add(mass, outerExponent) : add(1, outerExponent);
  const amplitude = mul(pow(a, p), pow(c, q));
  function primitiveTerm(monomial: Formula, index: Formula) {
    const factor = mul("x", monomial);
    return split(index, mul(factor, signedLog), div(factor, index));
  }
  const firstTerm = weighted ?? 1,
    secondTerm = weighted ? mul(weighted, last.power) : last.power;
  const reduced = mul(
    amplitude,
    add(
      mul(e, primitiveTerm(firstTerm, mass)),
      mul(f, primitiveTerm(secondTerm, degree)),
    ),
  );
  const coefficientsVanish = (gs: readonly Formula[]) =>
    constantGuards.length === 2 &&
    constantGuards.every((g) => gs.some((v) => same(v, g.condition)));
  // Verify the two Euler primitives term by term. A positive dilation of x
  // preserves both the signed base and the connected real component.
  function checksTerm(
    v: Formula,
    coefficient: Formula,
    source: Formula,
    index: Formula,
  ) {
    if (!node(v, "Multiply", 2) || !same(v[1], coefficient)) return false;
    const cases = branches(v[2], index);
    if (
      !cases ||
      !node(cases.regular, "Divide", 2) ||
      !same(cases.regular[2], index)
    )
      return false;
    const numerator = cases.regular[1];
    return (
      node(numerator, "Multiply", 2) &&
      numerator[1] === "x" &&
      same(numerator[2], source) &&
      node(cases.zero, "Multiply", 2) &&
      same(cases.zero[1], numerator) &&
      same(cases.zero[2], signedLog)
    );
  }
  function checksReduced(v: Formula) {
    return (
      node(v, "Multiply", 2) &&
      same(v[1], amplitude) &&
      node(v[2], "Add", 2) &&
      checksTerm(v[2][1], e, firstTerm, mass) &&
      checksTerm(v[2][2], f, secondTerm, degree)
    );
  }
  const positiveFlat = weighted
    ? mul(
        constants,
        split(add(m, 1), mul(xWeight, signedLog), div(xWeight, add(m, 1))),
      )
    : contiguous
      ? mul(constants, "x")
      : mul(
          constantBases,
          add(
            mul(e, "x"),
            mul(
              f,
              split(
                add(outerExponent, 1),
                ["Ln", "x"],
                div(pow("x", add(outerExponent, 1)), add(outerExponent, 1)),
              ),
            ),
          ),
        );
  const flat = contiguous
    ? positiveFlat
    : mul(
        constantBases,
        add(
          mul(e, "x"),
          mul(
            f,
            split(
              add(outerExponent, 1),
              signedLog,
              div(mul("x", last.power), add(outerExponent, 1)),
            ),
          ),
        ),
      );
  const finite = finiteBinomialSum(
    parameters,
    powered[0],
    powered[1],
    n,
    outerExponent,
    e,
    f,
    g === undefined ? undefined : { base: g, exponent: m, original: weighted! },
  );
  const literal = literalBinomialMoments(
    parameters,
    z,
    n,
    powered[0],
    powered[1],
    last.power,
    outerExponent,
    e,
    f,
    weighted ?? 1,
    m,
  );
  const pole =
    !weighted && contiguous
      ? (binomialPoleMoment(parameters, z, n, powered[0], powered[1], e, f) ??
        binomialPoleMoment(parameters, z, n, powered[1], powered[0], e, f))
      : undefined;
  const orderNames = finite?.orderNames ?? pole?.orderNames ?? [];
  const eligible = (
    integers: readonly string[],
    available: readonly Formula[],
  ) =>
    finite?.legacyAllowed &&
    finite.names.every(
      (name) =>
        integers.includes(name) &&
        available.some((condition) => same(condition, ["Greater", name, 0])),
    );
  const orderGuard = (name: string, available: readonly Formula[]) =>
    available.find(
      (g) =>
        same(g, ["GreaterEqual", name, 0]) || same(g, ["Greater", name, 0]),
    );
  const finiteOrders = (
    integers: readonly string[],
    available: readonly Formula[],
  ) =>
    orderNames.every(
      (name) => integers.includes(name) && orderGuard(name, available),
    );
  function value(
    integers: readonly string[] = [],
    available: readonly Formula[] = [],
  ): Formula {
    if (coefficientsVanish(available)) return reduced;
    if (finite && eligible(integers, available)) return finite.value;
    if (literal) return literal.value;
    if (finiteOrders(integers, available)) {
      if (finite) return finite.realValue;
      if (pole) return pole.value;
    }
    return split(
      n,
      flat,
      mul(scale, add(mul(e, moment(s)), mul(f, moment(s1)))),
    );
  }

  const common = [positive("positive-x", "x")];
  if (g !== undefined) common.push(positive("positive-scale", g));
  const offsets = [
    positive("first-offset-positive", a),
    positive("second-offset-positive", c),
  ];
  const nonzero = guard("nonzero-inner-exponent", ["NotEqual", n, 0]);
  const stationary = guard("zero-inner-exponent", ["Equal", n, 0]);
  const positiveConstant = [
    ...common,
    stationary,
    positive("first-constant-base-positive", add(a, b)),
    positive("second-constant-base-positive", add(c, d)),
  ];
  const cases = {
    constant: [stationary],
    euler: [
      ...common,
      ...offsets,
      positive("first-binomial-positive", A),
      positive("second-binomial-positive", C),
      positive("positive-moment-index", weighted ? mul(n, mass) : n),
      ...(!contiguous
        ? [positive("positive-second-index", mul(n, add(mass, outerExponent)))]
        : []),
    ],
    series: [
      ...common,
      ...offsets,
      nonzero,
      guard("nonintegral-index", ["Not", ["Element", s, "Integers"]]),
      ...(!contiguous
        ? [
            guard("nonintegral-second-index", [
              "Not",
              ["Element", s1, "Integers"],
            ]),
          ]
        : []),
      guard("first-series-disc", ["Less", ["Abs", u], 1]),
      guard("second-series-disc", ["Less", ["Abs", v], 1]),
    ],
  };
  // Identical declarations may occur after coefficients are identified.
  const knownGuards = new Map<string, Guard>();
  for (const key of Object.keys(cases) as (keyof typeof cases)[]) {
    cases[key] = cases[key]
      .map((g) => {
        const k = JSON.stringify(g.condition),
          known = knownGuards.get(k);
        if (known) return known;
        knownGuards.set(k, g);
        return g;
      })
      .filter((g, i, gs) => gs.indexOf(g) === i);
  }
  const resonantGuards = weighted
    ? [
        cases.constant.find((g) => g.id === "zero-inner-exponent")!,
        guard("reciprocal-weight", ["Equal", m, -1]),
      ]
    : [];
  const finiteGuards = (finite?.names ?? []).map((name) => {
    const g = positive("positive-integer-" + name, name);
    return knownGuards.get(JSON.stringify(g.condition)) ?? g;
  });
  const orderGuards = orderNames.map((name) =>
    guard("nonnegative-order-" + name, ["GreaterEqual", name, 0]),
  );
  const ring = new SparseRing(["x", ...parameters], "lex"),
    N = expand(ring, n)!,
    M = expand(ring, m)!,
    R = expand(ring, outerExponent)!;
  // n times the submitted exponent, kept polynomial. Only literals, free
  // coefficient polynomials and division by exactly n are permitted here.
  function cleared(k: Formula): ReturnType<typeof expand> {
    if (node(k, "Divide", 2) && same(k[2], n)) return expand(ring, k[1]);
    if (node(k, "Add", 2)) {
      const l = cleared(k[1]),
        r = cleared(k[2]);
      return l && r ? l.add(r) : undefined;
    }
    return expand(ring, k)?.mul(N);
  }
  function sameIndex(left: Formula, right: Formula) {
    const l = cleared(left),
      r = cleared(right);
    return !!l && !!r && l.equals(r);
  }
  // Read each submitted moment and check the derivative as an Euler moment,
  // or coefficientwise by (k)_j/(k+1)_j = k/(k+j) on the bidisc.
  function checkTerm(term: Formula, coefficient: Formula, j: number) {
    if (!node(term, "Multiply", 2) || !same(term[1], coefficient)) return false;
    const t = term[2];
    if (!node(t, "Divide", 2) || !node(t[1], "Multiply", 2)) return false;
    const power = t[1][1],
      F = t[1][2];
    if (
      !node(power, "Power", 2) ||
      !same(power[1], z) ||
      !node(F, "AppellF1", 6)
    )
      return false;
    const k = F[1],
      index = cleared(k);
    if (
      !index?.equals(M.add(ring.constant(1)).add(R.scale([BigInt(j), 1n]))) ||
      !sameIndex(power[2], k) ||
      !sameIndex(t[2], k) ||
      !sameIndex(F[4], add(k, 1))
    )
      return false;
    return (
      (same(F[2], neg(p)) &&
        same(F[3], neg(q)) &&
        same(F[5], u) &&
        same(F[6], v)) ||
      (same(F[2], neg(q)) &&
        same(F[3], neg(p)) &&
        same(F[5], v) &&
        same(F[6], u))
    );
  }
  const unchecked = (open: string): Verdict => ({
    status: "unchecked",
    reason:
      "The submitted antiderivative has an open domain or derivative obligation.",
    open: [open],
  });
  function assess(
    candidate: Formula,
    available: readonly Formula[],
    integers: readonly string[] = [],
  ): Verdict {
    if (coefficientsVanish(available) && checksReduced(candidate)) {
      return {
        status: "proven",
        used: constantGuards.map((g) => g.id),
        reason:
          "The two zero coefficients make the powered binomials constant wherever the input is defined. The two remaining monomials have degrees m and m+r under positive dilation. Differentiating x times each monomial divides out its degree plus one. At resonance the numerator is locally constant and log|x| supplies 1/x. At each admitted origin the difference quotient has the limit of the original continuous monomial.",
        artifact: {
          constantMultiplier: amplitude,
          monomials: [firstTerm, secondTerm],
          integrationIndices: [mass, degree],
          logarithm: signedLog,
        },
      };
    }
    if (
      finite &&
      node(candidate, "Sum", 2) &&
      finiteOrders(integers, available)
    ) {
      if (eligible(integers, available)) {
        const old = finite.assess(candidate);
        if (old.status === "proven")
          return { ...old, used: finiteGuards.map((g) => g.id) };
      }
      const proof = finite.assess(candidate, true);
      return proof.status === "proven"
        ? {
            ...proof,
            used: requestedGuards(
              finite.orderNames.map((name) => orderGuard(name, available)!),
            ).map((g) => g.id),
          }
        : proof;
    }
    if (pole && branches(candidate, "x") && finiteOrders(integers, available)) {
      const proof = pole.assess(candidate, available, integers);
      return proof.status === "proven"
        ? {
            ...proof,
            used: requestedGuards(
              orderNames.map((name) => orderGuard(name, available)!),
            ).map((g) => g.id),
          }
        : proof;
    }
    if (literal && !branches(candidate, n)) return literal.assess(candidate);
    const covered = (gs: Guard[]) =>
      gs.every((g) => available.some((a) => same(a, g.condition)));
    const stationaryBranch = branches(candidate, n)?.zero;
    if (
      covered([stationary]) &&
      stationaryBranch !== undefined &&
      same(stationaryBranch, flat)
    ) {
      return {
        status: "proven",
        used: [stationary.id],
        reason: weighted
          ? "When n=0 the three binomials are constants on the source domain. Positive dilation of x preserves each admitted real power (gx)^m and differentiates x(gx)^m to (m+1)(gx)^m. At an admitted origin the difference quotient has the same limit as the continuous weight. At m=-1 the original reciprocal excludes zero and the logarithm is log|x| on each component."
          : contiguous
            ? "When n=0 the original powered binomials and the outer linear factor are constant wherever they are defined. The proposed branch multiplies exactly this constant by x."
            : "The two powered binomials are constant when n=0. The independent outer exponent r retains the source power in x*x^r/(r+1), with log|x| on either half-line for r=-1. At each admitted zero the difference quotient has the limit of the original power.",
        artifact: {
          constantMultiplier: constants,
          weight: weighted ?? 1,
          constants: "one per connected component",
        },
      };
    }
    if (weighted && covered(resonantGuards)) {
      const pair = branches(candidate, n),
        term = pair?.zero;
      const weightCases =
        term && node(term, "Multiply", 2) && same(term[1], constants)
          ? branches(term[2], add(m, 1))
          : undefined;
      if (!weightCases || !same(weightCases.zero, mul(xWeight, signedLog)))
        return unchecked("real_logarithm_on_both_components");
      return {
        status: "proven",
        used: resonantGuards.map((g) => g.id),
        reason:
          "With n=0 and m=−1 the original reciprocal requires gx≠0. Then x^0=1 and the two powered bases are constants wherever the input is defined. The proposed branch is that same constant times log|x|/g. Its derivative is the original integrand on each half-line.",
        artifact: {
          constantMultiplier: constants,
          scale: g,
          sourceRequires: ["NotEqual", mul(g!, "x"), 0],
          constants: "one per connected component",
        },
      };
    }
    const chosen = covered(positiveConstant)
      ? "constant"
      : covered(cases.euler)
        ? "euler"
        : covered(cases.series)
          ? "series"
          : undefined;
    if (!chosen) return unchecked("real_binomial_power_cases");
    const pair = branches(candidate, n);
    if (!pair) return unchecked("inner_exponent_cases");
    if (chosen === "constant") {
      if (!weighted) {
        if (!same(pair.zero, positiveFlat))
          return unchecked("constant_binomials_and_outer_power");
        return {
          status: "proven",
          used: positiveConstant.map((g) => g.id),
          reason: contiguous
            ? "At n=0 all three binomials are constant on x>0. The proposed branch is x times that constant."
            : "At n=0 only the two powered binomials become constant. On x>0 the primitive of x^r is x^(r+1)/(r+1) for r≠−1 and log(x) at r=−1.",
          artifact: { constantBases, outerExponent, contiguous },
        };
      }
      const term = pair.zero;
      if (!node(term, "Multiply", 2) || !same(term[1], constants))
        return unchecked("constant_binomials");
      const pieces = branches(term[2], add(m, 1));
      if (
        !pieces ||
        (!same(pieces.zero, mul(xWeight, signedLog)) &&
          !same(pieces.zero, mul(xWeight, ["Ln", "x"]))) ||
        !same(pieces.regular, div(xWeight, add(m, 1)))
      )
        return unchecked("power_and_logarithm_branches");
      return {
        status: "proven",
        used: positiveConstant.map((g) => g.id),
        reason:
          "At zero inner exponent the binomials are constant. Differentiating x(gx)^m gives (m+1)(gx)^m; at m=-1 the logarithmic branch supplies the missing factor 1/x.",
        artifact: {
          constantMultiplier: constants,
          weight: weighted,
          resonance: ["Equal", m, -1],
        },
      };
    }
    const regular = pair.regular;
    if (
      !node(regular, "Multiply", 2) ||
      !same(regular[1], scale) ||
      !node(regular[2], "Add", 2)
    )
      return unchecked("appell_scale");
    const [, term0, term1] = regular[2];
    if (!(
      (checkTerm(term0, e, 0) && checkTerm(term1, f, 1)) ||
      (checkTerm(term1, e, 0) && checkTerm(term0, f, 1))
    ))
      return unchecked("appell_moment_derivatives");
    return {
      status: "proven",
      used: cases[chosen].map((g) => g.id),
      reason:
        chosen === "euler"
          ? "Euler's integral on the segment from zero to x^n gives the two moment derivatives. Their coefficients recover the linear binomial after the real chain rule."
          : "The two convergent Appell series can be differentiated locally term by term. The Pochhammer quotient cancels each differentiated exponent, yielding the product of the two binomial series.",
      artifact: {
        substitution: z,
        firstIndex: s,
        secondIndex: s1,
        argumentPair: [u, v],
        coefficientIdentity: contiguous
          ? "n (s+j) = m+1+n j for j=0,1"
          : "n s = 1 and n s1 = 1+r for outer exponent r",
        normalization:
          chosen === "euler"
            ? "https://dlmf.nist.gov/16.15.E1"
            : "https://dlmf.nist.gov/16.13.E1",
      },
    };
  }
  let t = "t";
  while (parameters.includes(t)) t += "1";
  const inverse = pow(t, div(1, n)),
    jacobian = div(pow(t, ["Subtract", div(1, n), 1]), n);
  function replaceZ(h: Formula): Formula {
    if (same(h, z)) return t;
    if (h === "x") return inverse;
    return typeof h === "object" ? [h[0], ...h.slice(1).map(replaceZ)] : h;
  }
  const substitution = {
    variable: t,
    forward: z,
    inverse,
    jacobian,
    transformed: mul(replaceZ(input), jacobian),
  };
  const substitutionGuards = [common[0], nonzero];
  function assessSubstitution(
    submitted: typeof substitution,
    available: readonly Formula[],
  ): Verdict {
    if (
      !substitutionGuards.every((g) =>
        available.some((a) => same(a, g.condition)),
      )
    )
      return unchecked("positive_half_line_and_nonzero_exponent");
    if (
      submitted.variable !== t ||
      !same(submitted.forward, z) ||
      !same(submitted.inverse, inverse) ||
      !same(submitted.jacobian, jacobian) ||
      !same(submitted.transformed, mul(replaceZ(input), jacobian))
    )
      return unchecked("substitution_jacobian_and_pullback");
    return {
      status: "proven",
      used: substitutionGuards.map((g) => g.id),
      reason:
        "On the positive half-line the nonzero real power is a smooth bijection. Substituting its inverse and its signed derivative preserves the original power bases on their domain.",
      artifact: {
        inversePositive: true,
        orientation: {
          increasing: ["Greater", n, 0],
          decreasing: ["Less", n, 0],
        },
        transformedVariable: t,
      },
    };
  }
  function requestedGuards(available: readonly Formula[]) {
    const guards = [
      ...constantGuards,
      ...finiteGuards,
      ...orderGuards,
      ...(pole
        ? orderNames.map((name) => positive("positive-integer-" + name, name))
        : []),
      ...resonantGuards,
      ...positiveConstant,
      ...new Map(
        Object.values(cases)
          .flat()
          .map((g) => [g.id, g]),
      ).values(),
    ];
    return available.map((f) => {
      const matched = guards.find((g) => same(g.condition, f));
      if (!matched) throw RangeError("Unknown binomial-power restriction");
      return matched;
    });
  }
  function component(anchor: string | number) {
    if (
      typeof anchor === "number"
        ? !Number.isSafeInteger(anchor)
        : !/^[a-zA-Z][a-zA-Z0-9_]*$/.test(anchor) ||
          anchor === "x" ||
          JSON.stringify(input).includes(JSON.stringify(anchor))
    )
      throw RangeError(
        "Expected an independent component anchor or an exact integer",
      );
    const chart = joinedBinomialMoment(input, anchor, parameters, {
      a,
      b,
      c,
      d,
      e,
      f,
      g,
      m,
      n,
      p,
      q,
      r: outerExponent,
    });
    const proposed = chart.value;
    const guards = [guard("same-real-component-as-anchor", chart.condition)];
    function assessComponent(candidate: Formula): Verdict {
      if (!same(candidate, proposed))
        return unchecked("joined_binomial_moments");
      return {
        status: "proven",
        used: guards.map((v) => v.id),
        reason:
          "Split the oriented segment at zero and at each affine root in the radial coordinate. The real Euler FD formula at the midpoint gives each definite difference, with finite one-sided endpoint values wherever the source is continuous. Summing consecutive differences fixes a single constant on the component. The fundamental theorem gives the source derivative at admitted interior junctions as well as throughout each open piece.",
        artifact: {
          anchor,
          cuts: chart.cuts,
          radialCoordinate: "|x|^n for n nonzero, |x| otherwise",
          convention:
            "real Euler integral, including convergent endpoint values",
          valueAtAnchor: 0,
          constants:
            "one independent additive constant per connected component",
        },
      };
    }
    async function result(
      candidate: Formula,
      raw: unknown,
      receipt: Receipt,
      integers: readonly string[] = [],
    ) {
      const names = [
        ...new Set([
          "x",
          ...parameters,
          ...(typeof anchor === "string" ? [anchor] : []),
        ]),
      ];
      const { variables, dictionaries } = realContext(names, integers);
      const trace = await makeTrace(
        expression(input),
        expression(candidate),
        raw,
        receipt,
        "integrate",
        "derivative_equals_input",
        assessComponent(candidate),
        "real Euler moments anchored on a connected interval",
        variables,
        dictionaries,
        "x",
        guards.map((g) => ({ id: g.id, expression: expression(g.condition) })),
      );
      return { value: candidate, trace };
    }
    return {
      method: "joined real Euler moments",
      value: () => structuredClone(proposed),
      assess: assessComponent,
      result,
      guards,
    };
  }
  const canonical = () =>
    canonicalBinomialMoment(input, parameters, {
      a,
      b,
      c,
      d,
      p,
      q,
      m,
      n,
      g,
      e,
      f,
      r: outerExponent,
    });
  function defaultValue(
    integers: readonly string[],
    available: readonly Formula[],
  ) {
    const previous = value(integers, available);
    return available.length ||
      assess(previous, available, integers).status === "proven"
      ? previous
      : canonical().value;
  }
  async function result(
    candidate: Formula,
    raw: unknown,
    receipt: Receipt,
    available: readonly Formula[] = [],
    integers: readonly string[] = [],
  ) {
    if (
      node(candidate, "Which", 4) &&
      Array.isArray(candidate[1]) &&
      candidate[1][0] === "And"
    ) {
      const chart = canonical();
      if (same(candidate, chart.value)) {
        const { variables, dictionaries } = realContext(
          ["x", ...parameters],
          integers,
          ["x"],
        );
        const id = "real-interior-or-principal-sector";
        const verdict: Verdict = {
          status: "proven",
          used: [id],
          reason:
            "All real interval boundaries occur at zero or a root of one of two radial affine factors. The first reachable representative is constant on its component. Midpoint Euler moments join at each admitted zero. In the complex sector x^n and both affine factors remain in the right half-plane. The real Euler integral for FD along the segment from 1 to x^n continues holomorphically, with derivative given by its endpoint. Both formulas vanish at the same anchor 1 on their overlap.",
          artifact: {
            normalization: "first reachable real representative",
            sector: chart.sector,
            orders: chart.orders,
            complexAnchor: 1,
          },
        };
        return {
          value: candidate,
          trace: await makeTrace(
            expression(input),
            expression(candidate),
            raw,
            receipt,
            "integrate",
            "derivative_equals_input",
            verdict,
            "component-normalized Lauricella moments",
            variables,
            dictionaries,
            "x",
            [{ id, expression: expression(chart.domain) }],
          ),
        };
      }
    }
    const { variables, dictionaries } = realContext(
      ["x", ...parameters],
      integers,
    );
    const requested = requestedGuards(available);
    const traceFor = (gs: Guard[]) =>
      makeTrace(
        expression(input),
        expression(candidate),
        raw,
        receipt,
        "integrate",
        "derivative_equals_input",
        assess(
          candidate,
          gs.map((g) => g.condition),
          integers,
        ),
        node(candidate, "Sum", 2)
          ? "differentiate a finite double binomial sum"
          : pole && branches(candidate, "x")
            ? "differentiate finite division and the reciprocal moment"
            : literal && !branches(candidate, n)
              ? "differentiate the finite expansion on each real component"
              : "check two binomial moments",
        variables,
        dictionaries,
        "x",
        gs.map((g) => ({ id: g.id, expression: expression(g.condition) })),
      );
    const trace = await traceFor(requested);
    if (
      requested.length === 0 &&
      trace.steps[0].assessment.remaining.some(
        (o) => o.id === "real_binomial_power_cases",
      )
    ) {
      const proofs = await Promise.all(Object.values(cases).map(traceFor));
      const signed = weighted ? await traceFor(resonantGuards) : undefined;
      const signedProven = signed?.summary.status === "valid";
      let polynomialCase;
      const alternativeValue = finite?.realValue ?? pole?.value;
      if (
        alternativeValue !== undefined &&
        orderNames.length &&
        receipt.engine === "checked-cas" &&
        same(candidate, value())
      ) {
        const conditions = orderGuards.map((g) => g.condition),
          integerDomains = [...new Set([...integers, ...orderNames])];
        const alternativeReceipt = {
          ...receipt,
          id: "binomial-expansion",
          representation: "MathJSON",
          command: JSON.stringify({
            operation: "finite_binomial_expansion",
            input,
            integerParameters: integerDomains,
            conditions,
          }),
          premises: orderGuards.map((g) => g.id),
        };
        polynomialCase = (
          await result(
            alternativeValue,
            {
              value: alternativeValue,
              method: pole
                ? "finite binomial division and a reciprocal moment"
                : "finite binomial expansion with real monomial degrees",
            },
            alternativeReceipt,
            conditions,
            integerDomains,
          )
        ).trace;
      }
      let constantCase;
      if (
        constantGuards.length &&
        receipt.engine === "checked-cas" &&
        same(candidate, value())
      ) {
        const conditions = constantGuards.map((g) => g.condition);
        const alternativeReceipt = {
          ...receipt,
          id: "constant-binomials",
          command: JSON.stringify({
            operation: "integrate_constant_binomials",
            input,
            conditions,
          }),
          premises: constantGuards.map((g) => g.id),
        };
        constantCase = (
          await result(
            reduced,
            {
              value: reduced,
              method: "integrate the two remaining real monomials",
            },
            alternativeReceipt,
            conditions,
            integers,
          )
        ).trace;
      }
      let componentProof;
      if (receipt.engine === "checked-cas" && same(candidate, value())) {
        let anchor = "componentAnchor";
        while (parameters.includes(anchor)) anchor += "A";
        const chart = component(anchor),
          alternative = chart.value();
        const command = JSON.stringify({
          operation: "integrate",
          input,
          componentAnchor: anchor,
          conditions: chart.guards.map((g) => g.condition),
        });
        componentProof = (
          await chart.result(
            alternative,
            { value: alternative, method: "anchored Euler moments" },
            {
              ...receipt,
              id: "component-primitive",
              command,
              premises: chart.guards.map((g) => g.id),
            },
            integers,
          )
        ).trace;
      }
      trace.steps[0].description = {
        kind: "integration.binomial_power_cases",
        params: {
          restricted: proofs,
          ...(componentProof && { onAnchorComponent: componentProof }),
          ...(constantCase && { constantCoefficients: constantCase }),
          ...(signedProven && { signedResonance: signed }),
          ...(polynomialCase && { alternativePolynomial: polynomialCase }),
          remaining: [
            "Not",
            [
              "Or",
              ...(signedProven
                ? [["And", ...resonantGuards.map((g) => g.condition)]]
                : []),
              ...Object.values(cases)
                .filter((_, i) => proofs[i].summary.status === "valid")
                .map((gs) => ["And", ...gs.map((g) => g.condition)]),
            ],
          ],
        },
      };
    }
    return { value: candidate, trace };
  }
  return {
    value,
    assess,
    result,
    cases,
    substitution,
    substitutionGuards,
    resonantGuards,
    guardIds: (available: readonly Formula[]) =>
      requestedGuards(available).map((g) => g.id),
    assessSubstitution,
    defaultValue,
    component,
  };
}
