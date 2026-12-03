import { quotientSeries } from "./quotient-series.ts";
import { shiftedSpecialMoment } from "./shifted-special-moments.ts";
import { quarticDifferential } from "./quartic-differentials.ts";
import { exponentialChartMoments } from "./angle-exponential-moments.ts";
import { regularAlgebraicChart } from "./regular-charts.ts";
import { mobiusLogLadder } from "./mobius-log-ladder.ts";
import {
  logarithmicProductDerivative,
  formalChain,
  doubleAngleRadical,
} from "./chain-products.ts";
import { gaussianWave } from "./gaussian-wave.ts";
import { fresnelProduct } from "./fresnel-product.ts";
import { legendreReduction } from "./legendre-reductions.ts";
import { logarithmicIntegral } from "./logarithmic-integral.ts";
import { rootSumPullback } from "./root-sum-pullback.ts";
import { logAffineForcing } from "./log-affine-forcing.ts";
import { logCoordinateMoments } from "./log-coordinate-moments.ts";
import { elementaryHyperbolicExponential } from "./elementary-hyperbolic-exponential.ts";
import { eulerWavePullback } from "./euler-wave-pullback.ts";
import { algebraicWaveChart } from "./algebraic-wave-chart.ts";
import { inverseWaveLadder } from "./inverse-wave-ladder.ts";
import { entireWaveAmplitude } from "./entire-wave-amplitude.ts";
import { eulerLogChart } from "./euler-log-chart.ts";
import { quadraticHarmonics } from "./quadratic-harmonics.ts";
import { elementaryDifferentialSpan } from "./elementary-differential-span.ts";
import { eulerConjugate } from "./euler-conjugate.ts";
import { integerInverseCoordinate } from "./integer-inverse-coordinate.ts";
import { logBinomialSection } from "./log-binomial-section.ts";
import { gaussianErrorPrimitive } from "./gaussian-error-primitive.ts";
import { dilogLogProduct } from "./dilog-log-products.ts";
import { logPolylogLadder } from "./log-polylog-ladder.ts";
import { weightedWavePowers } from "./weighted-wave-powers.ts";
import { eulerPowerCoordinate } from "./euler-power-coordinate.ts";
import { polynomialEuler } from "./polynomial-euler.ts";
import { logEulerParameters } from "./log-euler-parameters.ts";
import { oscillatoryIntegralMoments } from "./oscillatory-integral-moments.ts";
import { principalComposition } from "./principal-composition.ts";
import { monomialWavePullback } from "./monomial-wave-pullback.ts";
import { logisticMoment } from "./logistic-moment.ts";
import { nestedLogMoment } from "./nested-log-moment.ts";
import { specialFunctionMoments } from "./special-function-moments.ts";
import { exponentialPowerMoment } from "./exponential-power-moment.ts";
import { eulerProductMoment } from "./euler-product-moment.ts";
import { elementaryPullback } from "./elementary-pullback.ts";
import { upperGammaMoment } from "./upper-gamma-moment.ts";
import { binomialLogMoment } from "./binomial-log-moment.ts";
import { logPolylogMoments } from "./log-polylog-moments.ts";
import { inverseRationalParts } from "./inverse-rational-parts.ts";
import { quadraticPowerMoments } from "./quadratic-power-moments.ts";
import { partsBinomial } from "./parts-binomial.ts";
import { nestedRadical } from "./nested-radical.ts";
import { chebyshevDifferential } from "./chebyshev-differential.ts";
import { constantQuadraticPole } from "./constant-quadratic-pole.ts";
import { parametricConic } from "./parametric-conic.ts";
import { rationalPolePrimitive } from "./laurent-poles.ts";
import { eulerCoordinate } from "./euler-coordinate.ts";
import { logarithmicParts } from "./logarithmic-parts.ts";
import { exponentialRational } from "./exponential-rational.ts";
import { parametricWaveField } from "./parametric-wave-field.ts";
import { realWaveField } from "./real-wave-field.ts";
import { parametricCircularBeta } from "./parametric-circular-beta.ts";
import { oddWavePower } from "./odd-wave-power.ts";
import { inverseRadicalCoordinate } from "./inverse-radical-coordinate.ts";
import { shiftedCircularBeta } from "./shifted-circular-beta.ts";
import { circularBetaSum } from "./circular-beta-sum.ts";
import { oneWavePole } from "./one-wave-pole.ts";
import { algebraicLogSum } from "./algebraic-log-sum.ts";
import { besselMoment } from "./bessel-moment.ts";
import { quarticLogarithm } from "./quartic-logarithm.ts";
import { substitutionPrimitive } from "./substitution-primitives.ts";
import { logPowerProduct } from "./log-power-product.ts";
import { affineDenominatorStudy } from "./affine-denominator-result.ts";
import { binomialPowerStudy } from "./binomial-powers.ts";
import { exponentialIntegral } from "./exponential-integral.ts";
import { trigPolynomial } from "./trig-polynomial.ts";
import { waveSubstitution } from "./wave-substitution.ts";
import { harmonicMoments } from "./harmonic-moments.ts";
import { shiftedWave } from "./shifted-wave.ts";
import { namedIntegral } from "./named-integral.ts";
import { binomialGauss } from "./binomial-gauss.ts";
import { quadraticRadical } from "./quadratic-radical.ts";
import { waveSeriesComponent, waveTransport } from "./wave-series-component.ts";
import {
  cosineBoundaryPhase,
  cosineBoundaryTransport,
} from "./cosine-boundary.ts";
import {
  inverseWaveTransport,
  reciprocalInverseWave,
} from "./inverse-wave-transport.ts";
import { complexSecant } from "./complex-secant.ts";
import { waveQuadraticRadical } from "./wave-quadratic-radical.ts";
import { logWaveMoments } from "./log-wave-moments.ts";
import { reciprocalWave } from "./reciprocal-wave.ts";
import { tangentMoments } from "./tangent-moments.ts";
import { absoluteWave } from "./absolute-wave.ts";
import { inverseWaveSubstitution } from "./inverse-wave-substitution.ts";
import { circularBeta } from "./circular-beta.ts";
import { inverseTangentMoments } from "./inverse-tangent-moments.ts";
import { inverseMoments } from "./inverse-moments.ts";
import { rationalWave } from "./half-angle.ts";
import { trigLaurent } from "./trig-laurent.ts";
import { affineTrigPole } from "./affine-trigonometric-pole.ts";
import { monomialWave } from "./monomial-wave.ts";
import { trigSubstitution } from "./trig-substitution.ts";
import { latex, mathExpression, realContext } from "./mathjson.ts";
import { reciprocalPhase } from "./reciprocal-phase.ts";
import { exponentialLogProduct } from "./exponential-log-product.ts";
import { parametricRational } from "./parametric-rational.ts";
import { weightedLogPhase } from "./weighted-log-phase.ts";
import { logPhase } from "./log-phase.ts";
import { fresnelSubstitution } from "./fresnel-substitution.ts";
import { gaussianPhase, hyperbolicPhase } from "./gaussian-phase.ts";
import { weightedPhase, hyperbolicSquare } from "./weighted-phase.ts";
import { quadraticPhase } from "./quadratic-phase.ts";
import { halfIntegerQuotient } from "./half-integer.ts";
import { quadraticArctangent } from "./quadratic-arctangent.ts";
import { affinePower } from "./affine-power.ts";
import { primitiveDomainCounterexample } from "./primitive-definedness.ts";
import { polynomialPrimitive } from "./polynomial-primitive.ts";
import { logarithmicSubstitution } from "./log-substitution.ts";
import { quadraticLogs } from "./quadratic-logs.ts";
import {
  checkLogs,
  rationalDenominator,
  polePremises,
  proposeLogs,
  type Formula,
} from "./logarithmic.ts";
import {
  read,
  derivative,
  signs,
  Unsupported,
  type Expr,
} from "../prototypes/guided-integration/expressions.ts";
import {
  checkPrimitive,
  checkEqual,
} from "../prototypes/guided-integration/check.ts";
import {
  makeTrace,
  type Expression,
  type Receipt,
  type Verdict,
} from "./trace.ts";
import { asRationalPolynomial } from "../prototypes/polynomial-factorization/check.ts";
import {
  times,
  plus,
  rational,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
function rationalExpr([n, d]: Rational): Expr | undefined {
  const a = Number(n),
    b = Number(d);
  if (!Number.isSafeInteger(a) || !Number.isSafeInteger(b)) return;
  return b === 1 ? a : ["Divide", a, b];
}
// For P(x)exp(kx), choose Q so Q' + kQ = P by descending degree.
function exponentialPolynomial(
  p: Expr,
  phase: Expr,
  k: number,
): Expr | undefined {
  const coefficients = asRationalPolynomial(p);
  if (!coefficients || !k || coefficients.length > 32) return;
  let next = zero,
    horner: Expr = 0;
  for (let j = coefficients.length - 1; j >= 0; j--) {
    next = times(
      plus(coefficients[j], times([BigInt(-j - 1), 1n], next)),
      rational(1n, BigInt(k)),
    );
    const coefficient = rationalExpr(next);
    if (coefficient === undefined) return;
    horner =
      horner === 0
        ? coefficient
        : coefficient === 0
          ? mul(horner, x)
          : ["Add", coefficient, mul(horner, x)];
  }
  return mul(horner, ["Exp", phase]);
}
const x = "x";
const pow = (a: Expr, k: number): Expr =>
  k === 0 ? 1 : k === 1 ? a : ["Power", a, k];
const mul = (a: Expr, b: Expr): Expr =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const neg = (a: Expr): Expr => ["Negate", a];
function monomialDegree(a: Expr) {
  if (a === 1) return 0;
  if (a === x) return 1;
  if (
    Array.isArray(a) &&
    a[0] === "Power" &&
    a[1] === x &&
    typeof a[2] === "number"
  )
    return a[2];
}
type Oscillator = "Sin" | "Cos" | "Exp";
function slope(phase: Expr) {
  if (phase === x) return 1;
  if (typeof phase !== "object" || phase[0] !== "Multiply") return;
  const k = phase[1] === x ? phase[2] : phase[2] === x ? phase[1] : undefined;
  if (typeof k === "number" && k !== 0) return k;
  if (
    typeof k === "object" &&
    k[0] === "Negate" &&
    typeof k[1] === "number" &&
    k[1] !== 0
  )
    return -k[1];
}
function byParts(n: number, h: Oscillator, phase: Expr, k: number): Expr {
  const divide = (a: Expr): Expr => (k === 1 ? a : ["Divide", a, k]);
  const v = divide(
    h === "Sin"
      ? neg(["Cos", phase])
      : h === "Cos"
        ? ["Sin", phase]
        : ["Exp", phase],
  );
  if (!n) return v;
  const boundary = mul(pow(x, n), v);
  const residual = divide(
    mul(
      n,
      byParts(
        n - 1,
        h === "Sin" ? "Cos" : h === "Cos" ? "Sin" : "Exp",
        phase,
        k,
      ),
    ),
  );
  return [h === "Sin" ? "Add" : "Subtract", boundary, residual];
}
function candidate(f: Expr): { value: Expr; method: string } | undefined {
  if (typeof f === "number") return { value: mul(f, x), method: "constant" };
  const degree = monomialDegree(f);
  if (degree !== undefined && degree < 12)
    return {
      value: ["Divide", pow(x, degree + 1), degree + 1],
      method: "power rule",
    };
  if (typeof f !== "object") return;
  const [op, a, b] = f;
  if (op === "Sin" || op === "Cos" || op === "Exp") {
    const k = slope(a);
    if (k !== undefined)
      return { value: byParts(0, op, a, k), method: "elementary primitive" };
  }
  if (op === "Multiply")
    for (const [p, g] of [
      [a, b],
      [b, a],
    ]) {
      const degree = monomialDegree(p);
      const k = typeof g === "object" ? slope(g[1]) : undefined;
      if (
        degree !== undefined &&
        typeof g === "object" &&
        k !== undefined &&
        (g[0] === "Sin" || g[0] === "Cos" || g[0] === "Exp")
      )
        return {
          value: byParts(degree, g[0], g[1], k),
          method: "repeated integration by parts",
        };
      if (typeof g === "object" && g[0] === "Exp" && k !== undefined) {
        const value = exponentialPolynomial(p, g[1], k);
        if (value !== undefined)
          return {
            value,
            method:
              "polynomial coefficient recurrence for integration by parts",
          };
      }
    }
  if (
    op === "Power" &&
    b === 2 &&
    typeof a === "object" &&
    a[1] === x &&
    (a[0] === "Sin" || a[0] === "Cos")
  ) {
    return {
      value: [
        "Divide",
        [a[0] === "Sin" ? "Subtract" : "Add", x, mul(["Sin", x], ["Cos", x])],
        2,
      ],
      method: "quadratic trigonometric identity",
    };
  }
  if (op === "Divide" && typeof b === "object") {
    if (b[0] === "Add") {
      const square = b[1] === 1 ? b[2] : b[2] === 1 ? b[1] : undefined;
      if (
        typeof square === "object" &&
        square[0] === "Power" &&
        square[2] === 2 &&
        checkEqual(derivative(square[1], x), a, x).status === "proven"
      )
        return {
          value: ["Arctan", square[1]],
          method: "arctangent substitution",
        };
    }
    if (b[0] === "Power" && typeof b[2] === "number" && b[2] >= 2) {
      const g = b[1],
        dg = derivative(g, x),
        k = b[2] - 1;
      // Try integer chain factors from the bounded power fragment. The exact
      // differential check decides applicability for each candidate.
      for (let c = 1; c <= 12; c++)
        if (checkEqual(dg, mul(c, a), x).status === "proven")
          return {
            value: ["Divide", -1, mul(c * k, pow(g, k))],
            method: "substitution in a negative power",
          };
    }
  }
}
function logProblem(input: Formula) {
  const substitutionStudy =
    substitutionPrimitive(input) ??
    quarticLogarithm(input) ??
    besselMoment(input);
  if (substitutionStudy) return substitutionStudy;
  const ei = withinPolynomialBudget(() => exponentialIntegral(input));
  if (ei) return ei;
  const trig = withinPolynomialBudget(() => trigSubstitution(input));
  if (trig) return trig;
  const product = withinPolynomialBudget(() => exponentialLogProduct(input));
  if (product)
    return {
      ...product,
      premises: [positivePremise("log-positive", product.base)],
    };
  const rational = rationalDenominator(input);
  if (rational?.rest.length === 1)
    return {
      value: () => proposeLogs(rational, true),
      assess: (v: Formula) => checkLogs(rational, v),
      premises: polePremises(rational),
      method: "real partial fractions",
    };
  const arc = rational && quadraticArctangent(rational);
  if (arc) return arc;
  const quadratic = quadraticLogs(input),
    substitution = quadratic ? undefined : logarithmicSubstitution(input);
  const p = quadratic ?? substitution;
  if (!p)
    return withinPolynomialBudget(
      () =>
        algebraicLogSum(input) ??
        affineTrigPole(input, []) ??
        exponentialRational(input),
    );
  const g = p.denominator;
  return {
    value: p.value,
    assess: p.assess,
    method: quadratic ? "real partial fractions" : "logarithmic substitution",
    premises: substitution?.globallyNonzero
      ? []
      : [
          {
            id: "denominator-nonzero",
            expression: {
              latex: latex(g) + "\\ne 0",
              source: {
                syntax: "MathJSON",
                text: JSON.stringify(["NotEqual", g, 0]),
              },
            },
          },
        ],
  };
}
export type IntegrationContext = {
  cosineBoundary?: "upper-phase-limit";
  componentAnchor?: number | string;
  parameters?: readonly string[];
  integerParameters?: readonly string[];
  positiveBase?: Formula;
  positiveBases?: readonly Formula[];
};
function checkBoundary(input: Formula, context: IntegrationContext) {
  if (context.cosineBoundary === undefined) return;
  if (
    context.cosineBoundary !== "upper-phase-limit" ||
    !cosineBoundaryPhase(input) ||
    context.componentAnchor !== undefined
  )
    throw new Unsupported(
      "This boundary convention requires a shifted-secant quotient with canonical component anchors",
    );
}
function parameterNames({
  parameters: real = [],
  integerParameters: integers = [],
}: IntegrationContext) {
  if (!Array.isArray(real) || !Array.isArray(integers))
    throw new RangeError("Expected lists of real and integer parameters");
  const parameters = [...real, ...integers];
  if (
    parameters.some(
      (v) =>
        typeof v !== "string" ||
        !/^[a-zA-Z][a-zA-Z0-9_]*$/.test(v) ||
        v === "x",
    ) ||
    new Set(parameters).size !== parameters.length
  )
    throw new RangeError("Expected distinct parameters other than x");
  return [...parameters];
}
function withinPolynomialBudget<T>(run: () => T): T | undefined {
  try {
    return run();
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
  }
}
function phaseProblem(input: Formula, parameters: readonly string[]) {
  const problem:
    | {
        method: string;
        value(): Formula | undefined;
        assess(candidate: Formula): Verdict;
        premises?: { id: string; expression: Expression }[];
      }
    | undefined = withinPolynomialBudget(
    () =>
      quadraticPhase(input, parameters) ??
      weightedPhase(input, parameters) ??
      fresnelSubstitution(input, parameters) ??
      gaussianPhase(input, parameters) ??
      hyperbolicPhase(input, parameters) ??
      hyperbolicSquare(input, parameters) ??
      trigPolynomial(input, parameters) ??
      trigLaurent(input, parameters, true) ??
      (parameters.length ? affineTrigPole(input, parameters) : undefined) ??
      (parameters.length === 0 &&
      typeof input === "object" &&
      input.length === 2 &&
      typeof input[1] === "object" &&
      input[1][0] === "Sqrt"
        ? substitutionPrimitive(input)
        : undefined) ??
      monomialWave(input, parameters),
  );
  if (!problem) return;
  return {
    method: problem.method,
    premises: problem.premises ?? [],
    value: () => withinPolynomialBudget(() => problem.value()),
    assess: (candidate: Formula): Verdict =>
      withinPolynomialBudget(() => problem.assess(candidate)) ?? {
        status: "unchecked",
        reason: "The exact polynomial computation exceeded the checker budget.",
        open: ["phase_derivative_identity"],
      },
  };
}
function extraTrigProblem(
  input: Formula,
  parameters: readonly string[],
  cosineBoundary?: IntegrationContext["cosineBoundary"],
) {
  if (cosineBoundary) {
    const plan = cosineBoundaryTransport(input, parameters);
    if (!plan)
      throw new Unsupported(
        "Cosine boundary policy requires a supported shifted-secant quotient",
      );
    return plan;
  }
  // Retain the smooth elementary path, including its equivalent-form checker.
  if (!parameters.length) {
    try {
      if (candidate(read(input, x))) return;
    } catch (error) {
      if (!(error instanceof Unsupported)) throw error;
    }
  }
  const existing = withinPolynomialBudget(
    () =>
      trigLaurent(input, parameters) ??
      rationalWave(input, parameters) ??
      inverseMoments(input, parameters) ??
      waveSubstitution(input, parameters) ??
      shiftedWave(input, parameters, true) ??
      harmonicMoments(input, parameters) ??
      oneWavePole(input, parameters) ??
      inverseWaveSubstitution(input, parameters) ??
      absoluteWave(input, parameters) ??
      tangentMoments(input, parameters) ??
      reciprocalWave(input, parameters) ??
      logWaveMoments(input, parameters) ??
      quadraticRadical(input, parameters) ??
      waveQuadraticRadical(input, parameters) ??
      complexSecant(input, parameters) ??
      binomialGauss(input, parameters) ??
      namedIntegral(input, parameters) ??
      inverseTangentMoments(input, parameters) ??
      circularBeta(input, parameters) ??
      circularBetaSum(input, parameters) ??
      shiftedCircularBeta(input, parameters) ??
      inverseRadicalCoordinate(input, parameters) ??
      oddWavePower(input, parameters) ??
      parametricCircularBeta(input, parameters) ??
      realWaveField(input, parameters) ??
      parametricWaveField(input, parameters) ??
      waveTransport(input, parameters) ??
      inverseWaveTransport(input, parameters) ??
      waveTransport(input, parameters, "hyperbolic") ??
      waveTransport(input, parameters, "circular", "joined") ??
      logarithmicParts(input, parameters) ??
      eulerCoordinate(input) ??
      parametricConic(input, parameters) ??
      rationalPolePrimitive(input, parameters) ??
      constantQuadraticPole(input, parameters) ??
      chebyshevDifferential(input, parameters) ??
      nestedRadical(input, parameters) ??
      partsBinomial(input, parameters) ??
      quadraticPowerMoments(input, parameters) ??
      inverseRationalParts(input, parameters) ??
      logPolylogMoments(input, parameters) ??
      binomialLogMoment(input, parameters) ??
      upperGammaMoment(input, parameters) ??
      elementaryPullback(input, parameters) ??
      eulerProductMoment(input, parameters) ??
      exponentialPowerMoment(input, parameters) ??
      nestedLogMoment(input, parameters) ??
      specialFunctionMoments(input, parameters) ??
      logisticMoment(input, parameters) ??
      monomialWavePullback(input, parameters) ??
      reciprocalInverseWave(input, parameters) ??
      principalComposition(input, parameters) ??
      oscillatoryIntegralMoments(input, parameters) ??
      logEulerParameters(input, parameters) ??
      polynomialEuler(input, parameters) ??
      eulerPowerCoordinate(input, parameters) ??
      weightedWavePowers(input, parameters) ??
      logPolylogLadder(input, parameters) ??
      dilogLogProduct(input, parameters) ??
      gaussianErrorPrimitive(input, parameters) ??
      logBinomialSection(input, parameters) ??
      integerInverseCoordinate(input, parameters) ??
      eulerConjugate(input, parameters) ??
      elementaryDifferentialSpan(input, parameters) ??
      quadraticHarmonics(input, parameters) ??
      eulerLogChart(input, parameters) ??
      entireWaveAmplitude(input, parameters) ??
      inverseWaveLadder(input, parameters) ??
      algebraicWaveChart(input, parameters) ??
      eulerWavePullback(input, parameters) ??
      elementaryHyperbolicExponential(input, parameters) ??
      logCoordinateMoments(input, parameters) ??
      logAffineForcing(input, parameters) ??
      rootSumPullback(input, parameters) ??
      logarithmicIntegral(input, parameters) ??
      legendreReduction(input, parameters) ??
      fresnelProduct(input, parameters),
  );
  if (existing) return existing;
  // A budget exception in an earlier recognizer can preempt the inverse-angle ladder.
  return withinPolynomialBudget(() =>
    gaussianWave(input, parameters) ??
    logarithmicProductDerivative(input, parameters) ??
    formalChain(input, parameters) ??
    doubleAngleRadical(input, parameters) ??
    mobiusLogLadder(input, parameters) ??
    regularAlgebraicChart(input, parameters) ??
    exponentialChartMoments(input, parameters) ??
    quarticDifferential(input, parameters) ??
    shiftedSpecialMoment(input, parameters) ??
    inverseWaveLadder(input, parameters) ??
    quotientSeries(input, parameters)
  );
}
function positivePremise(id: string, base: Formula) {
  return {
    id,
    expression: {
      latex: latex(base) + ">0",
      source: {
        syntax: "MathJSON",
        text: JSON.stringify(["Greater", base, 0]),
      },
    },
  };
}
type WeightedLog = NonNullable<ReturnType<typeof weightedLogPhase>>;
function weightedGuards(problem: WeightedLog, context: IntegrationContext) {
  const bases = [
    ...(context.positiveBases ?? []),
    ...(context.positiveBase === undefined ? [] : [context.positiveBase]),
  ];
  const received: string[] = [];
  for (const base of bases) {
    const id =
      base === "x"
        ? "positive-base"
        : JSON.stringify(base) === JSON.stringify(problem.base)
          ? "positive-weight"
          : undefined;
    if (!id)
      throw new Unsupported(
        "The declared positive base must occur in the weighted logarithmic input",
      );
    if (!received.includes(id)) received.push(id);
  }
  return received;
}
async function weightedLogResult(
  problem: WeightedLog,
  input: Formula,
  candidate: Formula,
  raw: unknown,
  receipt: Receipt,
  context: IntegrationContext,
) {
  const parameters = parameterNames(context),
    declared = weightedGuards(problem, context);
  const names = realContext([x, ...parameters], context.integerParameters);
  const premises = [];
  if (declared.includes("positive-base") || problem.argument === "x")
    premises.push(positivePremise("positive-base", "x"));
  if (declared.includes("positive-weight"))
    premises.push(positivePremise("positive-weight", problem.base));
  if (problem.argument !== "x")
    premises.push(positivePremise("log-positive", problem.argument));
  const verdict = withinPolynomialBudget(() => problem.assess(candidate)) ?? {
    status: "unchecked" as const,
    reason: "Polynomial coefficient budget exceeded.",
    open: ["weighted_phase_identity"],
  };
  const trace = await makeTrace(
    mathExpression(input),
    mathExpression(candidate),
    raw,
    receipt,
    "integrate",
    "derivative_equals_input",
    verdict,
    "differentiate each weighted logarithmic branch",
    names.variables,
    names.dictionaries,
    x,
    premises,
  );
  return { value: candidate, trace };
}
function powerProductStudy(
  input: Formula,
  parameters: string[],
  context: IntegrationContext,
) {
  const family =
    affineDenominatorStudy(input, parameters) ??
    binomialPowerStudy(input, parameters) ??
    logPowerProduct(input, parameters);
  if (!family) return;
  const bases = [
    ...(context.positiveBases ?? []),
    ...(context.positiveBase === undefined ? [] : [context.positiveBase]),
  ];
  return {
    family,
    guards: bases.map((base): Formula => ["Greater", base, 0]),
    integers: context.integerParameters ?? [],
  };
}
export async function primitiveResult(
  input: Formula,
  candidate: Formula,
  raw: unknown,
  receipt: Receipt,
  context: IntegrationContext = {},
) {
  checkBoundary(input, context);
  const parameters = parameterNames(context);
  if (context.componentAnchor !== undefined) {
    const study = componentStudy(input, parameters, context);
    return study.result(candidate, raw, receipt, context.integerParameters);
  }
  const group = powerProductStudy(input, parameters, context);
  if (group)
    return group.family.result(
      candidate,
      raw,
      receipt,
      group.guards,
      group.integers,
    );
  const weighted = withinPolynomialBudget(() =>
    weightedLogPhase(input, parameters),
  );
  if (weighted)
    return weightedLogResult(weighted, input, candidate, raw, receipt, context);
  if (context.positiveBases?.length)
    throw new Unsupported(
      "Multiple positive bases require a supported weighted logarithmic input",
    );
  const power = affinePower(
    input,
    parameters,
    context.positiveBase,
    context.integerParameters,
  );
  const half = halfIntegerQuotient(input, parameters);
  if (
    half &&
    context.positiveBase !== undefined &&
    JSON.stringify(half.base) !== JSON.stringify(context.positiveBase)
  )
    throw new Unsupported(
      "The declared positive base differs from the integrand base",
    );
  const log = withinPolynomialBudget(() => logPhase(input, parameters));
  const reciprocal = reciprocalPhase(input, parameters);
  const guardedPhase = log ?? reciprocal;
  if (
    guardedPhase &&
    context.positiveBase !== undefined &&
    context.positiveBase !== "x"
  )
    throw new Unsupported(
      "The power base of a logarithmic monomial must match x",
    );
  const powered = power ?? half;
  if (powered || guardedPhase) {
    const evaluateClaim = (
      verdict: Verdict,
      integers: readonly string[] | undefined,
      positive?: Formula,
    ) => {
      const names = realContext([x, ...parameters], integers);
      const premises =
        positive === undefined
          ? []
          : [positivePremise("positive-base", positive)];
      if (log && log.argument !== "x")
        premises.push(positivePremise("log-positive", log.argument));
      if (guardedPhase?.reciprocal)
        premises.push({
          id: "nonzero-x",
          expression: {
            latex: "x\\ne 0",
            source: {
              syntax: "MathJSON",
              text: JSON.stringify(["NotEqual", "x", 0]),
            },
          },
        });
      return makeTrace(
        mathExpression(input),
        mathExpression(candidate),
        raw,
        receipt,
        "integrate",
        "derivative_equals_input",
        verdict,
        "differentiate each parameter branch on its domain",
        names.variables,
        names.dictionaries,
        x,
        premises,
      );
    };
    const verdict =
      powered?.assess(candidate) ??
      guardedPhase!.assess(candidate, context.positiveBase === "x");
    const trace = await evaluateClaim(
      verdict,
      context.integerParameters,
      context.positiveBase ??
        half?.base ??
        (log?.argument === "x" ? "x" : undefined),
    );
    const exponent = power?.exponent;
    if (
      power &&
      typeof exponent === "string" &&
      verdict.open?.includes("real_power_domain_at_nonpositive_base")
    ) {
      const base = power.base;
      const integers = [...(context.integerParameters ?? []), exponent];
      const positiveVerdict = affinePower(
        input,
        parameters,
        base,
        context.integerParameters,
      )!.assess(candidate);
      const integerVerdict = affinePower(
        input,
        parameters,
        undefined,
        integers,
      )!.assess(candidate);
      const [onPositiveBase, withIntegerExponent] = await Promise.all([
        evaluateClaim(positiveVerdict, context.integerParameters, base),
        evaluateClaim(integerVerdict, integers),
      ]);
      trace.steps[0].description = {
        kind: "integration.affine_power_cases",
        params: {
          onPositiveBase,
          withIntegerExponent,
          unresolved: [
            "And",
            ["LessEqual", base, 0],
            ["Not", ["Element", exponent, "Integers"]],
          ],
        },
      };
    }
    return { value: candidate, trace };
  }
  if (context.positiveBase !== undefined)
    throw new Unsupported(
      "The positive-base premise must match the base of a supported real power",
    );
  const poly = polynomialPrimitive(input, parameters);
  const rational = withinPolynomialBudget(() =>
    parametricRational(input, parameters),
  );
  const phase = phaseProblem(input, parameters);
  const domain =
    poly || phase || rational
      ? undefined
      : ((parameters.length ? undefined : logProblem(input)) ??
        extraTrigProblem(input, parameters, context.cosineBoundary));
  let domainVerdict =
    poly?.assess(candidate) ??
    rational?.assess(candidate) ??
    phase?.assess(candidate) ??
    domain?.assess(candidate);
  if (poly && domainVerdict?.status === "unchecked" && !parameters.length) {
    // A polynomial can have a submitted primitive written with smooth
    // transcendental identities or an arbitrary integration constant.
    try {
      const smooth = checkPrimitive(read(input, x), read(candidate, x), x);
      if (smooth.status !== "unchecked") domainVerdict = undefined;
    } catch (e) {
      if (!(e instanceof Unsupported)) throw e;
    }
  }
  if (domainVerdict) {
    const { variables, dictionaries } = realContext(
      [x, ...parameters],
      context.integerParameters,
      domain && "complexVariable" in domain && domain.complexVariable
        ? [x]
        : [],
    );
    const method = poly
      ? "differentiate polynomial in its declared coefficient ring"
      : (rational?.method ??
        phase?.method ??
        "differentiate on each connected component and clear denominators");
    const trace = await makeTrace(
      mathExpression(input),
      mathExpression(candidate),
      raw,
      receipt,
      "integrate",
      "derivative_equals_input",
      domainVerdict,
      method,
      variables,
      dictionaries,
      x,
      rational
        ? [
            {
              id: "nonzero-denominator",
              expression: {
                latex: latex(rational.denominator) + "\\ne 0",
                source: {
                  syntax: "MathJSON",
                  text: JSON.stringify(["NotEqual", rational.denominator, 0]),
                },
              },
            },
          ]
        : (phase?.premises ?? domain?.premises ?? []),
      context.cosineBoundary
        ? { "checked-cas": { cosineBoundary: context.cosineBoundary } }
        : {},
    );
    if (
      domain &&
      "nonElementarity" in domain &&
      typeof domain.nonElementarity === "function" &&
      domainVerdict.status === "proven"
    ) {
      const proof = await makeTrace(
        mathExpression(input),
        mathExpression("True"),
        true,
        receipt,
        "classify_primitive",
        "has_no_elementary_primitive",
        domain.nonElementarity(),
        "proofMethod" in domain
          ? String(domain.proofMethod)
          : "Liouville exponential criterion and pole order",
        variables,
        dictionaries,
        x,
        domain.premises,
      );
      Object.assign(trace.steps[0].description.params, {
        nonElementarity: proof,
      });
    }
    return { value: candidate, trace };
  }
  if (parameters.length) {
    const counterexample = primitiveDomainCounterexample(
      input,
      candidate,
      parameters,
    );
    const verdict = counterexample ?? {
      status: "unchecked" as const,
      reason:
        "A derivative proof on the full real parameter domain remains open",
      open: ["definedness_and_derivative"],
    };
    const { variables, dictionaries } = realContext(
      [x, ...parameters],
      context.integerParameters,
    );
    const trace = await makeTrace(
      mathExpression(input),
      mathExpression(candidate),
      raw,
      receipt,
      "integrate",
      "derivative_equals_input",
      verdict,
      "check real definedness at exact parameter specializations",
      variables,
      dictionaries,
      x,
    );
    return { value: candidate, trace };
  }
  const f = read(input, x),
    value = read(candidate, x);
  const check = checkPrimitive(f, value, x);
  let verdict: Verdict;
  if (check.status === "proven")
    verdict = {
      status: "proven",
      reason:
        "The candidate is smooth on the real line and its symbolic derivative equals the input",
      artifact: { derivative: derivative(value, x) },
    };
  else if (check.status === "refuted")
    verdict = {
      status: "refuted",
      reason: check.reason,
      artifact: { before: check.before, after: check.after },
      point: Object.fromEntries(
        Object.entries(check.point)
          .filter(
            ([k]) => k !== "C" || JSON.stringify([f, value]).includes('"C"'),
          )
          .map(([k, v]) => [k, { numerator: String(v), denominator: "1" }]),
      ),
    };
  else
    verdict = {
      status: "unchecked",
      reason: check.reason,
      open: ["definedness_and_derivative"],
    };
  const names = JSON.stringify([f, value]).includes('"C"') ? [x, "C"] : [x];
  const { variables, dictionaries } = realContext(names);
  const trace = await makeTrace(
    mathExpression(f),
    mathExpression(value),
    raw,
    receipt,
    "integrate",
    "derivative_equals_input",
    verdict,
    "differentiate candidate and verify exact identity",
    variables,
    dictionaries,
    x,
  );
  return { value, trace };
}
function componentStudy(
  input: Formula,
  parameters: string[],
  context: IntegrationContext,
) {
  const anchor = context.componentAnchor!;
  if (
    (typeof anchor === "string" && !parameters.includes(anchor)) ||
    context.positiveBase !== undefined ||
    context.positiveBases?.length
  )
    throw new Unsupported(
      "Component integration requires an independent declared anchor and its segment conditions",
    );
  const study = binomialPowerStudy(input, parameters);
  if (study) return study.component(anchor);
  const wave = withinPolynomialBudget(() =>
    waveSeriesComponent(input, parameters, anchor),
  );
  if (wave) return wave;
  throw new Unsupported("No component primitive for this integrand");
}
export async function integrate(
  input: Formula,
  context: IntegrationContext = {},
) {
  checkBoundary(input, context);
  const parameters = parameterNames(context);
  const receipt = {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    command: integrationCommand(input, parameters, context),
    ...(context.cosineBoundary
      ? { settings: { cosineBoundary: context.cosineBoundary } }
      : {}),
    representation: "MathJSON",
  };
  if (context.componentAnchor !== undefined) {
    const chart = componentStudy(input, parameters, context),
      value = chart.value();
    return chart.result(
      value,
      { value, method: chart.method },
      receipt,
      context.integerParameters,
    );
  }
  const group = powerProductStudy(input, parameters, context);
  if (group) {
    const value =
      "defaultValue" in group.family
        ? group.family.defaultValue(group.integers, group.guards)
        : group.family.value(group.integers);
    return group.family.result(
      value,
      { value, method: "power-product integration by parameter cases" },
      "guardIds" in group.family
        ? { ...receipt, premises: group.family.guardIds(group.guards) }
        : receipt,
      group.guards,
      group.integers,
    );
  }
  const weighted = withinPolynomialBudget(() =>
    weightedLogPhase(input, parameters),
  );
  if (weighted) {
    const value = weighted.value(),
      premises = weightedGuards(weighted, context);
    return weightedLogResult(
      weighted,
      input,
      value,
      { value, method: "integrate a power-weighted logarithmic phase" },
      { ...receipt, premises },
      context,
    );
  }
  if (context.positiveBases?.length)
    throw new Unsupported(
      "Multiple positive bases require a supported weighted logarithmic input",
    );
  const power = affinePower(
    input,
    parameters,
    context.positiveBase,
    context.integerParameters,
  );
  if (power) {
    const value = power.value(),
      positive = context.positiveBase;
    const call =
      positive === undefined
        ? receipt
        : { ...receipt, premises: ["positive-base"] };
    return primitiveResult(
      input,
      value,
      { value, method: "affine power with exceptional parameter branches" },
      call,
      context,
    );
  }
  const half = halfIntegerQuotient(input, parameters);
  if (half) {
    const value = half.value();
    if (value === undefined)
      throw new Unsupported("Primitive exceeds the polynomial output budget");
    return primitiveResult(
      input,
      value,
      {
        value,
        method: "integrate polynomial times an affine half-integer power",
      },
      context.positiveBase === undefined
        ? receipt
        : { ...receipt, premises: ["positive-base"] },
      context,
    );
  }
  const log = withinPolynomialBudget(() => logPhase(input, parameters));
  const phaseWithPower = log ?? reciprocalPhase(input, parameters);
  if (phaseWithPower) {
    const value = phaseWithPower.value();
    return primitiveResult(
      input,
      value,
      {
        value,
        method: log
          ? "integrate an affine logarithmic phase"
          : "substitute a monomial in a reciprocal phase",
      },
      context.positiveBase === undefined
        ? receipt
        : { ...receipt, premises: ["positive-base"] },
      context,
    );
  }
  if (context.positiveBase !== undefined)
    throw new Unsupported(
      "The positive-base premise must match the base of a supported real power",
    );
  const poly = polynomialPrimitive(input, parameters);
  const problem = poly
    ? { value: poly.value, method: "termwise polynomial integration" }
    : (withinPolynomialBudget(() => parametricRational(input, parameters)) ??
      phaseProblem(input, parameters) ??
      (parameters.length ? undefined : logProblem(input)) ??
      extraTrigProblem(input, parameters, context.cosineBoundary));
  if (problem) {
    const value = problem.value();
    if (value === undefined)
      throw new Unsupported("Primitive exceeds the output budget");
    return primitiveResult(
      input,
      value,
      { value, method: problem.method },
      receipt,
      context,
    );
  }
  if (parameters.length)
    throw new Unsupported("Outside the supported parametric integral fragment");
  const f = read(input, x);
  signs(f);
  const proposed = candidate(f);
  if (!proposed)
    throw new Unsupported("No implemented integration method applies");
  return primitiveResult(f, proposed.value, proposed, receipt);
}

export function integrationCommand(
  input: Formula,
  parameters: readonly string[],
  context: IntegrationContext = {},
) {
  const integers = context.integerParameters ?? [];
  return parameters.length ||
    context.componentAnchor !== undefined ||
    context.positiveBase !== undefined ||
    context.positiveBases?.length
    ? JSON.stringify({
        operation: "integrate",
        input,
        variable: "x",
        realParameters: parameters.filter((p) => !integers.includes(p)),
        integerParameters: integers.length ? integers : undefined,
        positiveBase: context.positiveBase,
        positiveBases: context.positiveBases,
        componentAnchor: context.componentAnchor,
        cosineBoundary: context.cosineBoundary,
      })
    : "integrate(" + JSON.stringify(input) + ",x)";
}

export async function unresolvedPrimitive(
  input: Expression,
  value: Expression,
  raw: unknown,
  receipt: Receipt,
  reason: string,
  context: IntegrationContext = {},
) {
  const { variables, dictionaries } = realContext(
    [x, ...parameterNames(context)],
    context.integerParameters,
  );
  const trace = await makeTrace(
    input,
    value,
    raw,
    receipt,
    "integrate",
    "derivative_equals_input",
    { status: "unchecked", reason, open: ["definedness_and_derivative"] },
    "unresolved real-domain primitive",
    variables,
    dictionaries,
    x,
  );
  return { value: raw, trace };
}
