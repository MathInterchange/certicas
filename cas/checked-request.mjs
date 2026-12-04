import { classifyPde } from "./pde-classification.ts";
import { diophantineLine } from "./diophantine-line.ts";
import { polynomialZTransform, elementaryTaylor } from "./series-transforms.ts";
import {
  rationalZTransform,
  rationalInverseZTransform,
} from "./rational-ztransform.ts";
import { cyclicCount } from "./cyclic-count.ts";
import { nilpotentDae } from "./nilpotent-dae.ts";
import { nearInteger } from "./near-integer.ts";
import { constructibleCosine } from "./constructible-cosine.ts";
import { angleIdentity } from "./angle-identities.ts";
import { polynomialDecomposition } from "./polynomial-decomposition.ts";
import { resultantRequest } from "./resultant-request.ts";
import { elementaryConstant } from "./elementary-constant.ts";
import { radicalIdentity } from "./real-radical-identity.ts";
import { linearDae } from "./linear-dae.ts";
import { coordinateRurRequest } from "./rur.mjs";
import { planarExponential, structuredMatrix } from "./structured-matrix.ts";
import { normalFormRequest } from "./matrix-normal-forms.ts";
import { numberTheory } from "./number-theory.ts";
import { nonnegativePolynomial } from "./nonnegative.ts";
import { centerManifold } from "./center-manifold.ts";
import { lieRank } from "./lie-rank.ts";
import { controlMatrix } from "./control-matrix.ts";
import { radicalQuintic } from "./radical-quintic.ts";
import { graphSolutions } from "./graph-solutions.ts";
import { periodicCosine } from "./periodic-cosine.ts";
import { realInequalities } from "./real-inequalities.ts";
import { algebraicSolutions } from "./algebraic-solutions.ts";
import { checkedLimit } from "./limits.ts";
import { specialValues } from "./special-values.ts";
import { analyticSeries } from "./analytic-series.ts";
import { inverseLaplace } from "./inverse-laplace.ts";
import {
  rationalForwardLaplace,
  rationalInverseLaplace,
} from "./rational-laplace.ts";
import { forwardLaplace } from "./laplace.ts";
import { exactSeries } from "./exact-series.ts";
import { restOscillator } from "./rest-oscillator.ts";
import { logDerivativeOde } from "./log-derivative-ode.ts";
import { monomialRiccati } from "./riccati-monomial.ts";
import { gaussianOde } from "./gaussian-ode.ts";
import { halfOrderBessel } from "./bessel-half.ts";
import { eulerCauchyStudy } from "./euler-cauchy.ts";
import { airyStudy } from "./airy-study.ts";
import { brusselatorResult } from "./brusselator.ts";
import { classicalPde } from "./classical-pde.ts";
import { combinatorialSeries } from "./combinatorial-series.ts";
import { checkedOperation } from "./compute.ts";
import { firstOrderStudy } from "./first-order-study.ts";
import { pendulumPeriod } from "./pendulum-period.mjs";
import { realAlgebra } from "./real-algebra.mjs";

import {
  basisRequest,
  conjugateLinearFactors,
  simplePartialFractions,
} from "./algebra-requests.ts";

export function ordinaryDifferentialEquation(source) {
  return (
    firstOrderStudy(source) ??
    airyStudy(source) ??
    eulerCauchyStudy(source) ??
    halfOrderBessel(source) ??
    gaussianOde(source) ??
    monomialRiccati(source) ??
    logDerivativeOde(source) ??
    restOscillator(source)
  );
}

// A study proposes a value and assesses submitted candidates on this request.
// Keep the lazy value on large models: checking another engine's proposal
// only requires the independent checker.
export function checkedRequest(input) {
  if (!input || typeof input !== "object" || Array.isArray(input)) return;
  const { relation: requestedRelation, ...source } = input;
  let study,
    relation = "defined_and_equal",
    domains = source.domains ?? {};
  if (source.command?.[0] === "DSolve") {
    study = ordinaryDifferentialEquation(source);
    relation = "complete_classical_solution_family";
    domains = { ...domains, ...study?.domains, [source.command[3]]: "real" };
  } else if (
    source.command?.[0] === "InverseLaplaceTransform" ||
    source.recipe?.kind === "inverse_laplace"
  ) {
    study = inverseLaplace(source) ?? rationalInverseLaplace(source);
    relation = "has_unilateral_laplace_transform";
  } else if (
    ["smith_normal_form", "jordan_form"].includes(source.recipe?.kind)
  ) {
    study = normalFormRequest(source);
    relation =
      source.recipe.kind === "jordan_form"
        ? "jordan_canonical_form"
        : "smith_normal_form_over_integers";
  } else if (source.command?.[0] === "RationalUnivariateRepresentation") {
    study = coordinateRurRequest(source);
    relation = "complete_solution_set";
  } else if (source.recipe?.kind === "linear_dae_ivp") {
    study = linearDae(source) ?? nilpotentDae(source);
    relation = "complete_classical_solution_family";
  } else if (source.recipe?.kind === "polynomial_decomposition") {
    study = polynomialDecomposition(source);
    relation = "polynomial_composition";
  } else if (
    source.command?.[0] === "Length" &&
    (study = cyclicCount(source))
  ) {
    relation = "cardinality_of_complex_solution_set";
  } else if (source.command?.[0] === "Series") {
    study = elementaryTaylor(source);
    relation = "taylor_expansion";
  } else if (source.command?.[0] === "ZTransform") {
    study = polynomialZTransform(source) ?? rationalZTransform(source);
    relation = "has_unilateral_z_transform";
  } else if (source.command?.[0] === "InverseZTransform") {
    study = rationalInverseZTransform(source);
    relation = "has_unilateral_z_transform";
  } else if (source.command?.[0] === "GroebnerBasis") {
    study = basisRequest(source);
    relation = "reduced_groebner_basis_of_ideal";
  } else if (
    source.command?.[0] === "Factor" &&
    source.coefficientField === "ComplexNumbers"
  ) {
    study = conjugateLinearFactors(source);
    relation = "complete_factorization";
  } else if (source.command?.[0] === "PartialFraction") {
    study = simplePartialFractions(source);
  } else if (source.command?.[0] === "Resultant") {
    study = resultantRequest(source);
    if (!study) return;
    relation = study.relation;
  } else if (source.recipe?.kind === "matrix_exponential") {
    study = planarExponential(source);
  } else if (source.recipe?.kind === "classify_pde") {
    study = classifyPde(source);
    relation = "principal_symbol_type";
  } else if (source.recipe?.kind === "solve_pde") {
    study = classicalPde(source);
    if (!study) return;
    relation = ["general solution", "unique classical solution"].includes(
      source.recipe.goal,
    )
      ? "complete_classical_solution_family"
      : "satisfies_pde_and_data";
    domains = Object.fromEntries(
      source.recipe.variables.map((v) => [v, "real"]),
    );
  } else if (source.recipe?.kind === "brusselator_jacobian") {
    study = brusselatorResult(source);
    relation =
      source.recipe.output === "callable"
        ? "jacobian_of_model"
        : "exact_jacobian_trace_sum";
  } else if (
    ["Solve", "IsPrime", "FactorInteger"].includes(source.command?.[0]) &&
    (study = numberTheory(source))
  ) {
    relation = study.relation ?? relation;
  } else if (
    source.command?.[0] === "Solve" &&
    (study =
      diophantineLine(source) ??
      algebraicSolutions(source) ??
      realInequalities(source) ??
      periodicCosine(source) ??
      graphSolutions(source) ??
      radicalQuintic(source))
  ) {
    relation = "complete_solution_set";
  } else if (source.problem?.operation === "center_manifold") {
    study = centerManifold(source);
    relation = "center_manifold_jet";
  } else if (source.command) {
    study = pendulumPeriod(source);
    if (study) {
      domains = { ...domains, [study.variable]: "real" };
      relation = study.relation ?? relation;
    } else
      study =
        combinatorialSeries(source) ??
        exactSeries(source) ??
        analyticSeries(source) ??
        specialValues(source) ??
        controlMatrix(source) ??
        structuredMatrix(source) ??
        nonnegativePolynomial(source) ??
        lieRank(source) ??
        checkedLimit(source) ??
        forwardLaplace(source) ??
        rationalForwardLaplace(source) ??
        constructibleCosine(source) ??
        angleIdentity(source) ??
        nearInteger(source) ??
        elementaryConstant(source) ??
        radicalIdentity(source) ??
        realAlgebra(source) ??
        checkedOperation(source.command);
  }
  if (
    !study ||
    (requestedRelation !== undefined && requestedRelation !== relation)
  )
    return;
  return Object.assign(study, {
    relation,
    domains: { ...study.domains, ...domains },
  });
}
