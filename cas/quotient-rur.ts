import {
  groebnerTermBudget,
  proposeGroebner,
  standardMonomials,
  verifyGroebner,
  type Ideal,
} from "./groebner.ts";
import { solveRationalColumns } from "./rational-elimination.ts";
export { solveRationalColumns };
import {
  boundedCoefficients,
  coefficients,
  format,
  one,
  zero,
  times,
  plus,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";

// Enumeration and basis verification have independent deterministic limits.
const rurBasisBudget = 10 * groebnerTermBudget;
export function proposeCoordinateRur(ideal: Ideal) {
  if (ideal.characteristic !== 0)
    throw RangeError("Expected coefficients in Q");
  const groebner = proposeGroebner(ideal, rurBasisBudget),
    quotient = standardMonomials(ideal, groebner, 96),
    { monomials, coordinates } = quotient;
  const d = monomials.length,
    xs = ideal.variables;
  if (!d) return;
  const unit = xs.map(() => 0),
    coordinateVectors = xs.map((_, j) =>
      coordinates(unit.map((e, i) => e + Number(i === j))),
    );
  // Try coordinates first, then small integer separating forms when several
  // solutions share every coordinate projection.
  const axes = xs.map((_, j) => unit.map((_, i) => Number(i === j))).reverse();
  const forms = [
    ...axes,
    xs.map((_, i) => i + 1),
    xs.map((_, i) => 2 ** i),
    xs.map((_, i) => 3 ** i),
  ];
  const multiplyBy = quotientColumns(quotient);
  for (const weights of forms) {
    const powers = coordinatePowers(quotient, weights, multiplyBy);
    const rows = monomials.map((_, i) => [
      ...powers.map((v) => v[i]),
      ...coordinateVectors.map((v) => v[i]),
    ]);
    const solution = solveRationalColumns(rows, d);
    if (!solution) continue;
    const [last, ...maps] = solution;
    const axis = axes.indexOf(weights) >= 0 ? weights.indexOf(1) : -1;
    let aux = "t";
    while (xs.includes(aux)) aux += "t";
    return {
      vars: axis >= 0 ? [...xs] : [...xs, aux],
      ...(axis >= 0 && { parameter_index: axis + 1 }),
      linear_form: axis >= 0 ? [] : [...weights, 1],
      elim: [...last.map(([n, d]) => format([-n, d])), format(one)],
      denom: ["1"],
      param: maps.map((v) => v.map(format)),
      groebner,
    };
  }
}

type Quotient = ReturnType<typeof standardMonomials>;
function quotientColumns(quotient: Quotient) {
  const cache = new Map<string, Rational[]>();
  return (m: number[], axis: number) => {
    const exponent = m.map((k, i) => k + Number(i === axis)),
      key = exponent.join(",");
    let v = cache.get(key);
    if (!v) {
      v = quotient.coordinates(exponent);
      cache.set(key, v);
    }
    return v;
  };
}
function coordinatePowers(
  quotient: Quotient,
  weights: number[],
  multiplyBy: ReturnType<typeof quotientColumns>,
) {
  const { monomials, coordinates } = quotient,
    d = monomials.length,
    unit = weights.map(() => 0);
  const columns = monomials.map((m) => {
    const col: Rational[] = Array(d).fill(zero);
    for (const [j, w] of weights.entries())
      if (w) {
        for (const [i, c] of multiplyBy(m, j).entries())
          if (c[0]) col[i] = plus(col[i], times(c, [BigInt(w), 1n]));
      }
    return col;
  });
  const powers = [coordinates(unit)];
  for (let k = 1; k <= d; k++) {
    const v: Rational[] = Array(d).fill(zero);
    for (const [j, c] of powers[k - 1].entries())
      if (c[0])
        for (let i = 0; i < d; i++)
          if (columns[j][i][0]) v[i] = plus(v[i], times(c, columns[j][i]));
    powers.push(v);
  }
  return powers;
}

// X_i = p_i(t) and e(t) = 0 inside the certified quotient give a
// surjection Q[T]/e -> Q[X]/I. Equality of dimensions makes it an isomorphism.
export function checkQuotientRur(
  ideal: Ideal,
  candidate: NonNullable<ReturnType<typeof proposeCoordinateRur>>,
) {
  if (
    ideal.characteristic !== 0 ||
    !candidate ||
    !Array.isArray(candidate.linear_form) ||
    candidate.param?.length !== ideal.variables.length ||
    JSON.stringify(coefficients(candidate.denom).map(format)) !== '["1"]' ||
    verifyGroebner(ideal, candidate.groebner, 4 * rurBasisBudget).status !==
      "proven"
  )
    return;
  const xs = ideal.variables,
    axis = candidate.parameter_index,
    aux = candidate.linear_form.length !== 0;
  let weights: number[];
  if (aux) {
    if (
      axis !== undefined ||
      !Array.isArray(candidate.vars) ||
      candidate.vars.length !== xs.length + 1 ||
      !xs.every((v, i) => candidate.vars[i] === v) ||
      typeof candidate.vars.at(-1) !== "string" ||
      !/^[a-z][a-z0-9]*$/.test(candidate.vars.at(-1)!) ||
      xs.includes(candidate.vars.at(-1)!) ||
      candidate.linear_form.length !== xs.length + 1 ||
      candidate.linear_form.at(-1) !== 1 ||
      !candidate.linear_form.every(
        (v) => Number.isSafeInteger(v) && Math.abs(v) <= 65536,
      )
    )
      return;
    weights = candidate.linear_form.slice(0, -1);
  } else {
    if (
      JSON.stringify(candidate.vars) !== JSON.stringify(xs) ||
      !Number.isInteger(axis) ||
      axis === undefined ||
      axis < 1 ||
      axis > xs.length
    )
      return;
    weights = xs.map((_, j) => Number(j === axis - 1));
  }
  const quotient = standardMonomials(ideal, candidate.groebner, 96),
    d = quotient.monomials.length,
    elim = boundedCoefficients(candidate.elim, 96);
  if (!d || elim.length !== d + 1 || format(elim[d]) !== "1") return;
  const powers = coordinatePowers(quotient, weights, quotientColumns(quotient));
  function agrees(p: Rational[], target: Rational[]) {
    return (
      p.length <= powers.length &&
      target.every(([num, den], i) => {
        let sum = zero;
        for (let j = 0; j < p.length; j++)
          if (p[j][0] && powers[j][i][0])
            sum = plus(sum, times(p[j], powers[j][i]));
        return sum[0] * den === num * sum[1];
      })
    );
  }
  if (!agrees(elim, Array(d).fill(zero))) return;
  for (let j = 0; j < xs.length; j++) {
    const p = boundedCoefficients(candidate.param[j], 96);
    if (
      p.length > d ||
      !agrees(
        p,
        quotient.coordinates(ideal.variables.map((_, k) => Number(k === j))),
      )
    )
      return;
  }
  return {
    quotientDimension: d,
    eliminantDegree: d,
    parameter: aux ? candidate.vars.at(-1) : xs[axis! - 1],
    ...(aux && { weights }),
    coordinatesChecked: xs.length,
  };
}
