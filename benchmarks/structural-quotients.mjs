// Degree slices for the leading quadrics, and Laurent coordinates for cyclic sums.
import { createHash } from "node:crypto";
import { gzipSync, gunzipSync } from "node:zlib";
import { join } from "node:path";
import { readFileSync, writeFileSync } from "node:fs";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { SparsePolynomial, SparseRing } from "../cas/sparse.ts";
import {
  parseIdealPolynomial,
  proposeBatchedBasis,
  proposeGroebner,
  printPolynomial,
  verifyGroebner,
  standardMonomials,
} from "../cas/groebner.ts";

import { graphDegree, checkGraphRelations } from "./graph-degree.mjs";
import { continueAffine } from "./affine-continuation.mjs";
import { guidedBasis, rationalGuidedBasis } from "../cas/graded-basis.ts";
import {
  quotientCoordinates,
  inverseMultiplication,
} from "./quotient-coordinates.mjs";
import { ecoEquations, interpolateQuotient } from "../cas/eco-quotient.ts";

const p = 1073741827n,
  cap = 24_000_000;
const degree = (e) => e.reduce((a, b) => a + b, 0);
function inv(x) {
  let a = x,
    b = p - 2n,
    r = 1n;
  while (b) {
    if (b % 2n) r = (r * a) % p;
    a = (a * a) % p;
    b /= 2n;
  }
  return r;
}
function* compositions(n, d) {
  if (n === 1) {
    yield [d];
    return;
  }
  for (let i = 0; i <= d; i++)
    for (const rest of compositions(n - 1, d - i)) yield [i, ...rest];
}
function katsura(input, result) {
  // Eliminate the highest-index variable from the highest-degree forms.
  const source = { ...input, characteristic: 0 };
  const polys = source.polynomials.map((s) => parseIdealPolynomial(source, s));
  const linear = polys.pop(),
    n = source.variables.length - 1,
    axis = n;
  if (!linear.terms.every(([e]) => degree(e) <= 1))
    throw Error("Expected an affine last equation");
  const ring = new SparseRing(source.variables.slice(0, n), source.order);
  const c = linear.terms.find(([e]) => e[axis] === 1)[1];
  const image = new SparsePolynomial(
    ring,
    linear.terms
      .filter(([e]) => degree(e) === 1 && !e[axis])
      .map(([e, a]) => [e.slice(0, n), a]),
  ).scale([-c[1], c[0]]);
  const forms = polys.map((f) => {
    let g = ring.constant(0);
    for (const [e, a] of f.terms)
      if (degree(e) === 2)
        g = g.add(
          new SparsePolynomial(ring, [[e.slice(0, n), a]]).mul(
            image.pow(e[axis]),
          ),
        );
    return g.terms.map(([e, [a, b]]) => [
      e,
      (((a * inv((b + p) % p)) % p) + p) % p,
    ]);
  });
  const leading = forms.map(() => []),
    hilbert = [1, n];
  result.hilbert = hilbert;
  result.operations = 0;
  let spent = 0;
  function charge(count) {
    spent += count;
    if (spent > cap)
      throw RangeError("prime-field term-operation budget exhausted");
  }
  try {
    for (let d = 2; d <= n + 1; d++) {
      result.atDegree = d;
      const cols = Array.from(compositions(n, d));
      const ids = new Map(cols.map((e, i) => [e.join(","), i]));
      const pivots = new Map();
      for (const [i, form] of forms.entries()) {
        for (const m of compositions(n, d - 2)) {
          // A leading monomial from the preceding generators yields a Koszul
          // syzygy with generator i. Its multiple is redundant at this degree.
          if (
            leading
              .slice(0, i)
              .some((rows) => rows.some((l) => l.every((v, j) => v <= m[j])))
          )
            continue;
          let row = new Map();
          charge(form.length);
          for (const [e, c] of form)
            row.set(ids.get(e.map((a, j) => a + m[j]).join(",")), c);
          while (row.size) {
            let h = Infinity;
            for (const col of row.keys()) if (col < h) h = col;
            const pivot = pivots.get(h),
              c = row.get(h);
            if (!pivot) {
              const invC = inv(c);
              charge(row.size);
              for (const [j, v] of row) row.set(j, (v * invC) % p);
              pivots.set(h, row);
              if (
                !leading
                  .slice(0, i + 1)
                  .some((rows) =>
                    rows.some((l) => l.every((v, j) => v <= cols[h][j])),
                  )
              )
                leading[i].push(cols[h]);
              break;
            }
            charge(pivot.size);
            for (const [j, v] of pivot) {
              const a = ((row.get(j) ?? 0n) - v * c) % p;
              if (a) row.set(j, a);
              else row.delete(j);
            }
          }
        }
      }
      hilbert.push(cols.length - pivots.size);
      if (hilbert.at(-1) === 0) {
        result.quotientUpperBound = hilbert.reduce((a, b) => a + b, 0);
        break;
      }
    }
  } finally {
    result.operations = Math.min(spent, cap);
  }
  result.stage = "highest homogeneous quotient only";
}

// z_(bm+j)=omega^b a_j, where the independent a_j and their inverse
// product parametrize a torus. Verify each coefficient in Q[omega] exactly.
function cyclicFamily(input, width, rootPower = 1, productPhase = 0) {
  const size = input.variables.length,
    order = size / width;
  const cyclotomic = order === 4 ? [1n, 0n, 1n] : [1n, 1n, 1n];
  for (const s of input.polynomials) {
    const groups = new Map();
    for (const [e, [c, den]] of parseIdealPolynomial(input, s).terms) {
      if (den !== 1n) throw Error("Expected integral cyclic generators");
      const powers = Array(width - 1).fill(0);
      let phase = 0;
      e.forEach((v, i) => {
        phase +=
          v *
          (rootPower * Math.floor(i / width) +
            (i % width === width - 1 ? productPhase : 0));
        if (i % width === width - 1)
          for (let j = 0; j < powers.length; j++) powers[j] -= v;
        else powers[i % width] += v;
      });
      const key = powers.join(","),
        row = groups.get(key) ?? Array(order).fill(0n);
      row[phase % order] += c;
      groups.set(key, row);
    }
    for (const row of groups.values()) {
      for (let j = order - 1; j >= 2; j--) {
        const c = row[j];
        for (let k = 0; k <= 2; k++) row[j - 2 + k] -= c * cyclotomic[k];
      }
      if (row.some((c) => c !== 0n))
        throw Error("Nonzero cyclic family residual");
    }
  }
  return {
    independentParameters: width - 1,
    rootOfUnityOrder: order,
    checkedEquations: input.polynomials.length,
  };
}
function cyclic(input, result) {
  const n = input.variables.length,
    vars = Array.from({ length: n - 1 }, (_, i) => [
      "u" + (i + 1),
      "v" + (i + 1),
    ]).flat();
  if (n === 8 || n === 9)
    result.positiveDimensionalFamily = cyclicFamily(input, n === 8 ? 2 : 3);
  const u = (j) => (j ? "u" + j : "1"),
    v = (j) => (j ? "v" + j : "1");
  // With u_j=z_1...z_j and v_j=1/u_j, each consecutive cyclic product
  // telescopes to u_(j+k) v_j. u_0=u_n=1 follows from the unit product.
  const polys = Array.from({ length: n - 1 }, (_, i) =>
    Array.from({ length: n }, (_, j) => u((j + i + 1) % n) + "*" + v(j)).join(
      " + ",
    ),
  );
  polys.push(
    ...Array.from(
      { length: n - 1 },
      (_, i) => u(i + 1) + "*" + v(i + 1) + " - 1",
    ),
  );
  const source = {
    ...input,
    variables: vars,
    polynomials: polys,
    characteristic: Number(p),
  };
  result.coords = vars.length;
  const proposal = proposeBatchedBasis(source, cap, true);
  result.chartRows = proposal.basis.length;
  result.chartDimension = standardMonomials(
    source,
    proposal,
    512,
  ).monomials.length;
  result.stage = "finite-field chart only";
}
function periodicBranches(input, result) {
  const z = input.variables,
    n = z.length,
    width = n === 8 ? 2 : 3,
    order = n / width;
  const primitivePowers = order === 4 ? [1, 3] : [1, 2];
  result.method =
    "split by a primitive periodic ratio and localize a complementary open set";
  result.periodicBranches = [];
  for (const rootPower of primitivePowers)
    for (let phase = 0; phase < order; phase++) {
      const check = cyclicFamily(input, width, rootPower, phase);
      result.periodicBranches.push({
        rootPower,
        productPhase: phase,
        dimension: check.independentParameters,
      });
    }
  const source = {
    ...input,
    characteristic: Number(p),
    variables: ["invMinor", ...z],
    polynomials: [
      ...input.polynomials,
      "invMinor*" +
        z[0] +
        "*" +
        z[width + 1] +
        " - invMinor*" +
        z[1] +
        "*" +
        z[width] +
        " - 1",
    ],
  };
  const candidate = proposeBatchedBasis(source, cap, true);
  result.chartRows = candidate.basis.length;
  result.stage = "computed complementary open chart at the trial prime";
}
// Write z_j = u_(j+1)/u_j, with u_0=1 and indices modulo n. Fix the
// multiplicative symmetry u_(kj)=u_j and clear only unit denominators.
function cyclicFixedLocus(input, result) {
  const n = input.variables.length;
  const multipliers = otherSymmetry
    ? n === 7
      ? [6]
      : n === 8
        ? [3, 5]
        : [4]
    : [n === 8 ? 3 : 2];
  const orbit = Array(n).fill(-1),
    orbits = [];
  for (let i = 1; i < n; i++)
    if (orbit[i] === -1) {
      const members = [i];
      orbit[i] = orbits.length;
      for (const j of members)
        for (const k of multipliers) {
          const target = (j * k) % n;
          if (orbit[target] === -1) {
            orbit[target] = orbits.length;
            members.push(target);
          }
        }
      orbits.push(members);
    }
  const names = [...orbits.map((_, i) => "u" + i), "unitInverse"],
    ring = new SparseRing(names, "grevlex");
  const generators = new Set();
  const integralSource = { ...input, characteristic: 0 };
  for (const text of input.polynomials) {
    const terms = parseIdealPolynomial(integralSource, text).terms.map(
      ([e, c]) => {
        const powers = Array(names.length).fill(0);
        e.forEach((v, j) => {
          const next = (j + 1) % n;
          if (next) powers[orbit[next]] += v;
          if (j) powers[orbit[j]] -= v;
        });
        return [powers, c];
      },
    );
    const shift = names.map((_, i) => Math.min(0, ...terms.map(([e]) => e[i])));
    const f = new SparsePolynomial(
      ring,
      terms.map(([e, c]) => [e.map((v, i) => v - shift[i]), c]),
    );
    if (f.terms.length) generators.add(printPolynomial(f));
  }
  generators.add(names.join("*") + " - 1");
  const locus = { ...input, variables: names, polynomials: [...generators] };
  result.method =
    "cyclic unit ratios with partial products fixed by a multiplier";
  result.multipliers = multipliers;
  result.termBudget = input.characteristic ? cap : 3_000_000;
  result.verifyTermBudget = 4 * result.termBudget;
  if (!input.characteristic) delete result.prime;
  result.orbits = orbits;
  result.fixedEquations = locus.polynomials;
  const candidate = proposeGroebner(locus);
  const assessment = verifyGroebner(locus, candidate);
  if (assessment.status !== "proven") throw RangeError(assessment.reason);
  result.fixedBasis = candidate.basis;
  result.stage = "certified basis on the symmetry locus";
  try {
    result.fixedDimension = standardMonomials(
      locus,
      candidate,
      512,
    ).monomials.length;
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    result.staircaseStop = e.message;
  }
}
// The final lag sets t*a_s=s. Eliminate t, compute the finite quotient in
// the coefficient variables first, and leave the requested graph order open.
function ecoCoefficientQuotient(input, result) {
  const n = input.variables.length - 1,
    field = { ...input, characteristic: Number(p) };
  const original = field.polynomials.map((s) => parseIdealPolynomial(input, s));
  const expected = ecoEquations(field.variables);
  if (
    original.length !== expected.length ||
    original.some(
      (f, i) =>
        printPolynomial(f) !==
        printPolynomial(parseIdealPolynomial(input, expected[i])),
    )
  )
    throw Error("Expected the normalized Eco equations");
  if (deflateEco) {
    // A=(1-Y)B, B_0=1. The source lags are second differences
    // of R_k=sum_j B_j*B_(j+k), with R_s=R_(s+1)=0.
    const vars = Array.from({ length: n - 1 }, (_, i) => "b" + (i + 1)),
      coeff = ["1", ...vars];
    const constants = Array(n + 2).fill(0);
    for (let k = n; k >= 1; k--)
      constants[k - 1] = 2 * constants[k] - constants[k + 1] + k;
    const equations = Array.from(
      { length: n - 1 },
      (_, lag) =>
        Array.from(
          { length: n - lag },
          (_, j) => n + "*" + coeff[j] + "*" + coeff[j + lag],
        ).join(" + ") +
        " - " +
        constants[lag] +
        "*" +
        coeff[n - 1],
    );
    const reduced = { ...field, variables: vars, polynomials: equations };
    result.method =
      "deflate the forced linear factor, reconstruct coefficient autocorrelations by second differences";
    result.guide = {};
    result.lift = {};
    const polys = equations.map((f) => parseIdealPolynomial(reduced, f));
    if (resumeAffine) {
      result.method +=
        "; continue after degree six with memoized monomial normal forms";
    }
    const candidate = resumeAffine
      ? continueAffine(polys, p, cap, 6, result)
      : guidedBasis(polys, p, cap, result.guide, result.lift);
    const checked = verifyGroebner(reduced, {
      basis: candidate.basis.map(printPolynomial),
      pairs: [],
      degreeWitness: candidate.witness,
    });
    if (checked.status !== "proven") throw RangeError(checked.reason);
    result.scaleFreeDimension = checked.artifact.dimension;
    result.stage = "certified deflated modular quotient";
    return;
  }
  let axes = Array.from({ length: n }, (_, i) => i);
  if (ecoOrder === "reverse") axes.reverse();
  if (ecoOrder === "edges")
    axes = axes.map((i) => (i % 2 ? n - 1 - (i - 1) / 2 : i / 2));
  const ring = new SparseRing(
    axes.map((i) => field.variables[i]),
    field.order,
  );
  result.coefficientOrder = ring.variables;
  const generators = original
    .map(
      (f, i) =>
        new SparsePolynomial(
          ring,
          f.terms.map(([e, [a, b]]) => {
            const power = e.slice(0, -1);
            if (i < n && !e[n]) power[n - 1]++;
            return [
              axes.map((j) => power[j]),
              [a * (e[n] ? BigInt(n) : 1n), b],
            ];
          }),
        ),
    )
    .filter((f) => f.terms.length);
  if (generators.length !== n) throw Error("Unexpected elimination rank");
  result.method =
    "eliminate the scale by the last lag, then lift the complete intersection";
  result.expectedLength = 2 ** (n - 1);
  result.guide = {};
  result.lift = {};
  let reconstructionOps = 0;
  if (ecoRational) {
    result.method += " over the rationals";
    delete result.prime;
    delete result.guide;
    delete result.lift;
    result.liftingPrime = String((643n << 806n) + 1n);
  }
  let archived;
  if (archivedGraph) {
    const bytes = readFileSync(
      new URL("./results/g36-scale-quotient.json.gz", import.meta.url),
    );
    const { source, reduced, proposal } = JSON.parse(gunzipSync(bytes));
    if (
      JSON.stringify(source) !== JSON.stringify(input) ||
      JSON.stringify(reduced.variables) !== JSON.stringify(ring.variables) ||
      reduced.polynomials.length !== generators.length ||
      reduced.characteristic !== 0 ||
      reduced.order !== input.order ||
      reduced.polynomials.some((s, i) => s !== printPolynomial(generators[i]))
    )
      throw Error("Archive does not describe the selected Eco quotient");
    delete result.guide;
    delete result.lift;
    const receipt = verifyGroebner(reduced, proposal);
    if (receipt.status !== "proven") throw Error(receipt.reason);
    result.archiveSHA256 = createHash("sha256").update(bytes).digest("hex");
    result.scaleFreeDimension = receipt.artifact.dimension;
    const image = { ...reduced, characteristic: Number(p) };
    if (sliceDegree) {
      delete result.prime;
      result.method =
        "exact graph dependencies in the rational coefficient quotient";
      result.slice = { requestedDegree: sliceDegree };
      const graphRing = new SparseRing(input.variables, input.order);
      const exactBasis = proposal.basis.map((s) =>
        parseIdealPolynomial(reduced, s),
      );
      result.relations = graphDegree(
        exactBasis,
        graphRing,
        n,
        sliceDegree,
        cap,
        result.slice,
      );
      result.membership = checkGraphRelations(
        exactBasis,
        result.relations.map((s) => parseIdealPolynomial(input, s)),
        n,
        12_000_000,
      );
      if (result.membership.failed !== -1)
        throw Error("graph row failed exact quotient check");
      result.stage =
        "complete rational target relations through the requested degree";
      return;
    }
    archived = proposal.basis.map((s) => {
      const row = parseIdealPolynomial(image, s);
      const q = parseIdealPolynomial(reduced, s);
      if (
        q.terms[0][0].join() !== row.terms[0][0].join() ||
        row.terms[0][1][0] !== 1n
      )
        throw Error("Bad quotient specialization");
      return row;
    });
  }
  const solved = archived
    ? { basis: archived }
    : ecoRational
      ? rationalGuidedBasis(generators, cap, (count) => {
          reconstructionOps += count;
          if (reconstructionOps > 3_000_000)
            throw RangeError("rational reconstruction budget exhausted");
        })
      : guidedBasis(generators, p, cap, result.guide, result.lift);
  if (ecoRational) result.reconstructionOps = reconstructionOps;
  const candidate = {
    basis: solved.basis.map(printPolynomial),
    pairs: [],
    degreeWitness: solved.witness,
  };
  const reduced = {
    ...field,
    characteristic: ecoRational ? 0 : Number(p),
    variables: ring.variables,
    polynomials: generators.map(printPolynomial),
  };
  const check = archived ? undefined : verifyGroebner(reduced, candidate);
  if (check && check.status !== "proven") throw RangeError(check.reason);
  if (check) result.scaleFreeDimension = check.artifact.dimension;
  result.stage = archived
    ? "replayed archived rational quotient"
    : ecoRational
      ? "certified rational quotient with scale eliminated"
      : "certified modular quotient with scale eliminated";
  if (ecoRational) {
    result.receipt = check.artifact;
    if (saveQuotient) {
      const file = result.case.toLowerCase() + "-scale-quotient.json.gz";
      const bytes = gzipSync(
        JSON.stringify({ source: input, reduced, proposal: candidate }) + "\n",
        { level: 9 },
      );
      writeFileSync(join(saveQuotient, file), bytes);
      result.quotientArchive = {
        file,
        bytes: bytes.length,
        sha256: createHash("sha256").update(bytes).digest("hex"),
      };
    }
    return;
  }
  if (!scaleGraph) return;
  // The scale-free staircase spans the quotient through degree D-1. Thus
  // every minimal target leading monomial has degree at most D. Multiplying
  // all columns by the same unit a_s^D permits interpolation without inversion.
  const sourceCost = archived
    ? 0
    : result.guide.operations + result.lift.operations;
  let spent = 0;
  function charge(count) {
    spent += count;
    if (sourceCost + spent > cap)
      throw RangeError("scale graph exceeds shared term-operation budget");
  }
  const quotient = quotientCoordinates(
    solved.basis,
    result.scaleFreeDimension,
    p,
    charge,
  );
  const D = 1 + Math.max(...quotient.standard.map(degree)),
    scaleAxis = axes.indexOf(n - 1);
  if (!inverseGraph) result.commonDenominatorPower = D;
  result.graphMethod = inverseGraph
    ? "sparse inverse multiplication"
    : "common unit denominator";
  result.graphColumns = 0;
  const powers = [1n];
  for (let j = 1; j <= D; j++) {
    charge(1);
    powers.push((powers[j - 1] * BigInt(n)) % p);
  }
  try {
    const solve = inverseGraph
      ? inverseMultiplication(quotient, scaleAxis, p, charge, result)
      : undefined;
    const cache = new Map();
    function inverseColumn(e) {
      const k = e[n],
        key = e.join(",");
      if (!k) return quotient.normal(axes.map((i) => e[i]));
      if (!cache.has(key)) {
        const before = [...e];
        before[n]--;
        const column = solve(inverseColumn(before));
        charge(column.size);
        for (const [i, c] of column) column.set(i, (c * BigInt(n)) % p);
        cache.set(key, column);
      }
      return cache.get(key);
    }
    const rows = interpolateQuotient(
      field.variables,
      p,
      result.scaleFreeDimension,
      (e) => {
        result.graphColumns++;
        if (solve) {
          const out = Array(quotient.dimension).fill(0n);
          for (const [i, c] of inverseColumn(e)) out[i] = c;
          return out;
        }
        const k = e[n];
        if (k > D)
          throw Error("Graph degree exceeds the scale-free spanning bound");
        const m = axes.map((i) => e[i]);
        m[scaleAxis] += D - k;
        const column = quotient.column(m);
        if (k)
          for (let j = 0; j < column.length; j++)
            if (column[j]) {
              charge(1);
              column[j] = (column[j] * powers[k]) % p;
            }
        return column;
      },
      charge,
      (a) => [a, 1n],
    );
    result.graphRows = rows.length;
    result.stage = "modular graph basis interpolated in requested order";
  } finally {
    result.graphOperations = Math.min(spent, cap - sourceCost);
  }
}
const ecoOrder =
  process.argv.find((a) => a.startsWith("--eco-order="))?.slice(12) ??
  "original";
if (!["original", "reverse", "edges"].includes(ecoOrder))
  throw Error("Unknown Eco coefficient order");
const saveQuotient = process.argv
  .find((a) => a.startsWith("--save-quotient="))
  ?.slice(16);
const ecoRational = process.argv.includes("--eco-rational");
const sliceDegree = Number(
  process.argv.find((a) => a.startsWith("--graph-degree="))?.split("=")[1] ?? 0,
);
const archivedGraph =
  sliceDegree > 0 || process.argv.includes("--archived-graph");
const inverseGraph = archivedGraph || process.argv.includes("--inverse-graph");
const scaleGraph = inverseGraph || process.argv.includes("--scale-graph");
const resumeAffine = process.argv.includes("--continue-affine");
const deflateEco = resumeAffine || process.argv.includes("--deflate-eco");
const ecoScale =
  ecoRational ||
  scaleGraph ||
  deflateEco ||
  process.argv.includes("--eco-scale");
const otherSymmetry = process.argv.includes("--other-symmetry");
const fixed = otherSymmetry || process.argv.includes("--fixed-locus");
const period = process.argv.includes("--period-split");
const trial = [
  {
    enabled: ecoScale,
    cases: archivedGraph ? [36] : resumeAffine ? [37] : [36, 37],
    run: ecoCoefficientQuotient,
  },
  { enabled: fixed, cases: [17, 18, 33, 34], run: cyclicFixedLocus },
  { enabled: period, cases: [33, 34], run: periodicBranches },
].find((t) => t.enabled);
const selected = trial?.cases ?? [8, 7, 10, 9, 35, 18, 17, 33, 34];
if (process.argv.includes("--one")) {
  const { input, id } = JSON.parse(readFileSync(0, "utf8")),
    start = performance.now();
  const isK = input.variables[0] === "x0";
  const result = {
    case: id,
    method: isK
      ? "graded leading quadrics with Koszul pruning"
      : "cyclic partial-product torus coordinates",
    field: input.characteristic,
    prime: Number(p),
    termBudget: cap,
  };
  try {
    const run = trial?.run ?? (isK ? katsura : cyclic);
    run(input, result);
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    result.stop = e.message;
  }
  result.elapsedMs = Math.round(performance.now() - start);
  console.log(JSON.stringify(result));
} else {
  const rows = new Map();
  for (const l of readFileSync(
    new URL("./results/comparison.jsonl", import.meta.url),
    "utf8",
  ).split("\n")) {
    if (!l.includes('"family":"G"')) continue;
    const r = JSON.parse(l);
    if (r.mode === "kernel" && r.family === "G") rows.set(r.index, r.input);
  }
  for (const i of selected) {
    const id = "G" + i,
      run = spawnSync(
        process.execPath,
        [fileURLToPath(import.meta.url), "--one", ...process.argv.slice(2)],
        {
          input: JSON.stringify({ input: rows.get(i), id }),
          encoding: "utf8",
          timeout: 120000,
          killSignal: "SIGKILL",
        },
      );
    if (run.error?.code === "ETIMEDOUT")
      console.log(
        JSON.stringify({
          case: id,
          stop: "120-second wall limit",
          elapsedMs: 120000,
        }),
      );
    else if (run.error || run.status !== 0)
      throw run.error ?? Error(run.stderr);
    else process.stdout.write(run.stdout);
  }
}
