import { symmetricCubicRur } from "./symmetric-cubic-rur.ts";
import { parse } from "../prototypes/guided-integration/notation.ts";
import { translate } from "./normalize-mathjson.mjs";
import { printPolynomial } from "./groebner.ts";
import { checkQuotientRur, proposeCoordinateRur } from "./quotient-rur.ts";
import { realLifts } from "./real-root-isolation.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  add,
  coefficients,
  plus,
  one,
  quotientRemainder,
  times,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";
function inputIdeal(source) {
  const cmd = source.command;
  if (
    !Array.isArray(cmd) ||
    cmd.length !== 4 ||
    cmd[0] !== "RationalUnivariateRepresentation" ||
    cmd[3] !== "RationalNumbers" ||
    cmd[1]?.[0] !== "List" ||
    cmd[2]?.[0] !== "List" ||
    Object.keys(source).some(
      (k) =>
        ![
          "command",
          "domains",
          "relation",
          "coefficientField",
          "polynomials",
          "variables",
          "requested",
          "premises",
        ].includes(k),
    ) ||
    (source.relation !== undefined &&
      source.relation !== "complete_solution_set") ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.coefficientField !== undefined &&
      source.coefficientField !== "QQ") ||
    (source.requested !== undefined &&
      JSON.stringify(source.requested) !==
        JSON.stringify([
          "separating_form",
          "eliminant",
          "lifting_denominator",
          "coordinate_maps",
          "real_solutions",
        ]))
  )
    return;
  const variables = cmd[2].slice(1);
  if (
    !variables.length ||
    variables.length > 10 ||
    new Set(variables).size !== variables.length ||
    variables.some(
      (x) => typeof x !== "string" || !/^[a-z][a-z0-9]*$/.test(x),
    ) ||
    (source.variables !== undefined &&
      JSON.stringify(source.variables) !== JSON.stringify(variables)) ||
    (source.domains !== undefined &&
      (!source.domains ||
        Object.keys(source.domains).length !== variables.length ||
        variables.some((x) => source.domains[x] !== "complex")))
  )
    return;
  const ring = new SparseRing(variables, "grevlex");
  const polys = cmd[1].slice(1).map((f) => expand(ring, translate(f)));
  if (!polys.length || polys.some((p) => !p)) return;
  if (source.polynomials !== undefined) {
    if (
      !Array.isArray(source.polynomials) ||
      source.polynomials.length !== polys.length
    )
      return;
    for (const [i, s] of source.polynomials.entries()) {
      if (typeof s !== "string") return;
      let expression;
      try {
        expression = parse(s, variables);
      } catch {
        return;
      }
      if (!expand(ring, translate(expression))?.equals(polys[i])) return;
    }
  }
  return {
    variables,
    polynomials: polys.map(printPolynomial),
    characteristic: 0,
    order: "grevlex",
  };
}
export function coordinateRurRequest(source) {
  const ideal = inputIdeal(source);
  if (!ideal) return;
  const symmetric = symmetricCubicRur(ideal);
  if (symmetric)
    return {
      ...symmetric,
      relation: "complete_solution_set",
      domains: Object.fromEntries(ideal.variables.map((x) => [x, "complex"])),
    };
  return {
    relation: "complete_solution_set",
    domains: Object.fromEntries(ideal.variables.map((x) => [x, "complex"])),
    propose() {
      try {
        const candidate = proposeCoordinateRur(ideal);
        if (!candidate)
          return {
            unsupported:
              "No separating input coordinate in the bounded quotient algebra",
          };
        return {
          value: {
            ...candidate,
            liftPrecisionBits: 224,
            ...realLifts(candidate.elim, candidate.param, 224).propose(),
          },
        };
      } catch (e) {
        if (e instanceof RangeError) return { unsupported: e.message };
        throw e;
      }
    },
    assess(value) {
      return assessRurLifting(source, value);
    },
  };
}
// Check the coordinate-parameter convention from J_rur/check.jl. A component
// can satisfy every equation while omitting other components of the system.
export function assessRurLifting(source, candidate) {
  const open = (reason, names = ["verify_rur"]) => ({
    status: "unchecked",
    reason,
    open: names,
  });
  if (candidate?.ratioIntervals !== undefined) {
    const ideal = inputIdeal(source);
    return (
      (ideal && symmetricCubicRur(ideal)?.assess(candidate)) ??
      open("The symmetric cubic partition proof does not match this ideal.")
    );
  }
  if (candidate?.groebner !== undefined) {
    try {
      const ideal = inputIdeal(source);
      if (!ideal)
        return open(
          "The rational ideal or its variable declarations do not match the request.",
        );
      const quotient = checkQuotientRur(ideal, candidate);
      if (!quotient)
        return open(
          "The submitted representation does not establish an isomorphism with the input quotient algebra.",
          ["quotient_isomorphism"],
        );
      if (
        !realLifts(
          candidate.elim,
          candidate.param,
          candidate.liftPrecisionBits,
        ).check(candidate.realIntervals, candidate.solutions)
      )
        return open(
          "The real-root intervals and lifted coordinates do not cover the real solutions.",
          ["real_root_isolation_and_matching"],
        );
      return {
        status: "proven",
        reason:
          "The verified Gröbner basis fixes the quotient dimension. Its generators equal the submitted coordinate maps and its parameter satisfies the monic eliminant of that degree, proving an isomorphism. The squarefree polynomial parametrizes every complex solution once. Sturm counts cover every real root; rational intervals specify the exact roots and bound the error of each displayed coordinate.",
        artifact: {
          ...quotient,
          realSolutions: candidate.solutions.length,
          coordinateAbsoluteErrorBound:
            "2^-" +
            ((candidate.liftPrecisionBits ??
              (candidate.elim.length > 65 ? 224 : 112)) -
              1),
          squarefree: true,
        },
      };
    } catch (e) {
      if (
        e instanceof TypeError ||
        e instanceof RangeError ||
        e instanceof SyntaxError
      )
        return open("Invalid quotient or isolation evidence.");
      throw e;
    }
  }
  const cmd = source?.command;
  if (
    (source?.premises !== undefined &&
      (!Array.isArray(source.premises) || source.premises.length)) ||
    (source?.relation !== undefined &&
      source.relation !== "complete_solution_set") ||
    (source?.coefficientField !== undefined && source.coefficientField !== "QQ")
  )
    return open(
      "The lifting checker requires an unrestricted rational-coefficient system and a solution-set claim.",
    );
  if (
    cmd?.[0] !== "RationalUnivariateRepresentation" ||
    cmd[3] !== "RationalNumbers" ||
    cmd[1]?.[0] !== "List" ||
    cmd[2]?.[0] !== "List"
  )
    return open(
      "Expected a polynomial system over Q with its ordered indeterminates.",
    );
  const vars = cmd[2].slice(1);
  if (
    !vars.length ||
    new Set(vars).size !== vars.length ||
    vars.some((v) => typeof v !== "string") ||
    (source.domains !== undefined &&
      (Object.keys(source.domains ?? {}).length !== vars.length ||
        vars.some((v) => source.domains?.[v] !== "complex")))
  )
    return open(
      "The coordinate order and complex domain must agree with the input system.",
    );
  const {
    vars: order,
    linear_form,
    parameter_index,
    elim,
    denom,
    param,
  } = candidate ?? {};
  if (
    !Array.isArray(order) ||
    order.length !== vars.length ||
    new Set(order).size !== vars.length ||
    vars.some((v) => !order.includes(v)) ||
    !Array.isArray(linear_form) ||
    linear_form.length ||
    !Array.isArray(param)
  )
    return open(
      "Expected the coordinate-parameter RUR convention with a permutation of the input variables.",
    );
  const axis =
    parameter_index === undefined
      ? vars.indexOf(order.at(-1))
      : parameter_index - 1;
  if (
    (parameter_index !== undefined && !Number.isInteger(parameter_index)) ||
    axis < 0 ||
    axis >= vars.length
  )
    return open("Invalid separating coordinate.");
  try {
    const polynomial = coefficients(elim),
      denominator = coefficients(denom);
    if (polynomial.length < 2)
      return open("A nonconstant eliminant is required.");
    const isZero = (p) => p.length === 1 && p[0][0] === 0n;
    const rem = (p, q = polynomial) => quotientRemainder(p, q).remainder;
    const coprime = (p, q) => {
      while (!isZero(q)) [p, q] = [q, rem(p, q)];
      return p.length === 1 && !isZero(p);
    };
    const derivative = polynomial
      .slice(1)
      .map((c, i) => times(c, [BigInt(i + 1), 1n]));
    if (!coprime(polynomial, derivative) || !coprime(polynomial, denominator))
      return open(
        "The squarefree eliminant and nonvanishing lifting denominator obligations remain open.",
      );
    // Horner multiplication with reduction at each shift avoids exceeding the
    // dense kernel's 64-degree budget when two high-degree residues multiply.
    const shift = (p) => (isZero(p) ? [zero] : rem([zero, ...p]));
    const product = (p, q) =>
      q.reduceRight(
        (acc, c) =>
          add(
            shift(acc),
            p.map((k) => times(k, c)),
          ),
        [zero],
      );
    const power = (p, e) => {
      let r = [one];
      for (let i = 0; i < e; i++) r = product(r, p);
      return r;
    };
    const d = rem(denominator),
      parameter = shift(d);
    const raw = param.map(coefficients).map((p) => rem(p));
    if (raw.length === vars.length - 1)
      raw.splice(order.indexOf(vars[axis]), 0, parameter);
    if (raw.length !== vars.length)
      return open("Expected one coordinate map per input variable.");
    const maps = vars.map((v) => raw[order.indexOf(v)]);
    const diff = (a, b) =>
      add(
        a,
        b.map(([n, d]) => [-n, d]),
      );
    if (!isZero(diff(maps[axis], parameter)))
      return open("The coordinate selected as parameter must lift to t.");
    const ring = new SparseRing(vars, "lex");
    const inputs = cmd[1].slice(1).map((expr) => expand(ring, expr));
    if (!inputs.length || inputs.some((p) => !p))
      return open("An input is outside the exact polynomial fragment.");
    // Rational roots omitted by the lifting give exact counterexamples to the
    // full request, including when all lifted roots satisfy every equation.
    const points = [
      vars.map(() => 0),
      ...vars.flatMap((_, i) =>
        [1, -1].map((s) => vars.map((__, j) => (i === j ? s : 0))),
      ),
    ];
    const at = (p, t) =>
      p.reduceRight((a, c) => plus(times(a, [BigInt(t), 1n]), c), zero);
    const residualAt = (p, point) =>
      p.terms.reduce((s, [m, c]) => {
        const factor = m.reduce(
          (k, e, j) => k * BigInt(point[j]) ** BigInt(e),
          1n,
        );
        return plus(s, times(c, [factor, 1n]));
      }, zero);
    for (const point of points) {
      if (inputs.some((p) => residualAt(p, point)[0] !== 0n)) continue;
      const t = point[axis];
      if (
        at(polynomial, t)[0] !== 0n ||
        maps.some(
          (p, i) =>
            !isZero(
              diff([at(p, t)], [times(at(d, t), [BigInt(point[i]), 1n])]),
            ),
        )
      ) {
        return {
          status: "refuted",
          reason:
            "An exact rational solution of the input system is absent from the claimed lifting.",
          point: Object.fromEntries(
            vars.map((v, i) => [
              v,
              { numerator: String(point[i]), denominator: "1" },
            ]),
          ),
        };
      }
    }
    for (const p of inputs) {
      const degree = Math.max(
        0,
        ...p.terms.map(([m]) => m.reduce((a, b) => a + b, 0)),
      );
      let residual = [zero];
      for (const [m, c] of p.terms) {
        let term = power(d, degree - m.reduce((a, b) => a + b, 0));
        for (let i = 0; i < m.length; i++)
          term = product(term, power(maps[i], m[i]));
        residual = add(
          residual,
          term.map((a) => times(a, c)),
        );
      }
      if (!isZero(residual))
        return open(
          "Polynomial substitution has a nonzero remainder modulo the submitted eliminant.",
          ["lifting_identity"],
        );
    }
    return {
      ...open(
        "Every lifted root satisfies the system. Exhaustion of the input variety and the reported real solutions remain open.",
        [
          "all_system_solutions_represented",
          "real_root_isolation_and_matching",
        ],
      ),
      artifact: {
        coefficientField: "QQ",
        liftingIdentities: "proven",
        equations: inputs.length,
        eliminationDegree: polynomial.length - 1,
        separatingCoordinate: vars[axis],
      },
    };
  } catch (e) {
    if (!(e instanceof RangeError || e instanceof TypeError)) throw e;
    return open(
      "Invalid exact coefficient or polynomial exceeding the dense arithmetic budget.",
    );
  }
}
