// Measure preconditioning on the open G systems. A chart basis is an
// intermediate result; it must still be transported to the frozen parent.
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { readFileSync } from "node:fs";
import { SparseRing, SparsePolynomial } from "../cas/sparse.ts";
import {
  parseIdealPolynomial,
  printPolynomial,
  proposeBatchedBasis,
  proposeGroebner,
  standardMonomials,
  verifyGroebner,
} from "../cas/groebner.ts";

function substitute(polys, axis, image) {
  const ring = image.ring;
  return polys.map((f) => {
    let result = ring.constant(0);
    for (const [e, c] of f.terms) {
      const term = new SparsePolynomial(ring, [
        [e.filter((_, j) => j !== axis), c],
      ]);
      result = result.add(term.mul(image.pow(e[axis])));
    }
    return result;
  });
}
function chart(input) {
  let vars = input.variables,
    method = [];
  let polys = input.polynomials.map((s) =>
    parseIdealPolynomial({ ...input, characteristic: 0 }, s),
  );
  const last = polys.at(-1),
    [product, constant] = last.terms;
  if (
    last.terms.length === 2 &&
    product[0].every((e) => e === 1) &&
    product[1][0] === 1n &&
    constant[0].every((e) => !e) &&
    constant[1][0] === -1n &&
    polys
      .slice(0, -1)
      .every(
        (f) =>
          new Set(f.terms.map(([e]) => e.reduce((a, b) => a + b, 0))).size ===
          1,
      )
  ) {
    const axis = vars.length - 1;
    vars = vars.slice(0, -1);
    polys = substitute(
      polys.slice(0, -1),
      axis,
      new SparseRing(vars, input.order).constant(1),
    );
    method.push(
      "dehomogenize on the unit-product chart; localization and scale extension pending",
    );
  }
  const linear = polys.find((f) =>
    f.terms.every(([e]) => e.reduce((a, b) => a + b, 0) <= 1),
  );
  if (!linear) throw Error("No affine equation in the selected system");
  const [lead, c] = linear.terms[0],
    axis = lead.indexOf(1);
  method.push("eliminate " + vars[axis] + " by the affine equation");
  vars = vars.filter((_, j) => j !== axis);
  const ring = new SparseRing(vars, input.order);
  const image = new SparsePolynomial(
    ring,
    linear.terms.slice(1).map(([e, v]) => [e.filter((_, j) => j !== axis), v]),
  ).scale([-c[1], c[0]]);
  polys = substitute(
    polys.filter((f) => f !== linear),
    axis,
    image,
  );
  // Eco systems also have u*v=k. On this chart u is a unit. Substitute
  // v=k/u and clear one denominator per equation before finite-field F4.
  if (process.argv.includes("--unit")) {
    const relation = polys.find(
      (f) =>
        f.terms.length === 2 &&
        f.terms[0][0].filter((e) => e === 1).length === 2 &&
        f.terms[0][0].every((e) => e === 0 || e === 1) &&
        f.terms[1][0].every((e) => e === 0) &&
        f.terms[0][1][0] === 1n,
    );
    if (!relation) throw Error("No unit binomial");
    const [u, v] = relation.terms[0][0].flatMap((e, j) => (e ? [j] : []));
    const [constant, den] = relation.terms[1][1];
    if (den !== 1n || !constant)
      throw Error("Expected an integral nonzero product");
    method.push(
      "substitute " +
        vars[v] +
        "=" +
        -constant +
        "/" +
        vars[u] +
        " on the unit chart",
    );
    vars = vars.filter((_, j) => j !== v);
    const target = new SparseRing(vars, input.order);
    polys = polys
      .filter((f) => f !== relation)
      .map((f) => {
        const highest = Math.max(...f.terms.map(([e]) => e[v]));
        return new SparsePolynomial(
          target,
          f.terms.map(([e, [n, d]]) => [
            e
              .map((k, j) => (j === u ? k + highest - e[v] : k))
              .filter((_, j) => j !== v),
            [n * (-constant) ** BigInt(e[v]), d],
          ]),
        );
      });
  }
  if (process.argv.includes("--saturate")) {
    // The eliminated ratio is given by image; the remaining ratios are the
    // coordinate generators. Inverting their product removes every zero face.
    let product = image;
    for (const name of vars) product = product.mul(image.ring.generator(name));
    vars = [...vars, "inverseProduct"];
    const target = new SparseRing(vars, input.order);
    const embed = (f, power) =>
      new SparsePolynomial(
        target,
        f.terms.map(([e, c]) => [[...e, power], c]),
      );
    polys = [
      ...polys.map((f) => embed(f, 0)),
      embed(product, 1).sub(target.constant(1)),
    ];
    method.push(
      "localize all ratios by adjoining the inverse of their product",
    );
  }
  return {
    method,
    source: {
      ...input,
      variables: vars,
      characteristic: 1073741827,
      polynomials: polys.map(printPolynomial),
    },
  };
}
// Homogenize short relations from the z_n=1 chart, rotate their variables,
// and return to the same chart. Each rotated consequence holds on the torus.
function orbitRelations(input, source, basis) {
  const ring = new SparseRing(source.variables, source.order);
  const eliminated = source.variables.reduce(
    (f, v) => f.sub(ring.generator(v)),
    ring.constant(-1),
  );
  const n = input.variables.length;
  const relations = new Set(source.polynomials);
  const selected = basis
    .map((s) => parseIdealPolynomial(source, s))
    .sort((a, b) => a.terms.length - b.terms.length)
    .slice(0, 8);
  const degree = (e) => e.reduce((a, b) => a + b, 0);
  for (const f of selected) {
    const d = degree(f.terms[0][0]);
    for (let shift = 1; shift < n; shift++) {
      let result = ring.constant(0);
      for (const [e, c] of f.terms) {
        const homogeneous = [0, ...e, d - degree(e)];
        const rotated = homogeneous.map(
          (_, j) => homogeneous[(j + n - shift) % n],
        );
        const term = new SparsePolynomial(ring, [[rotated.slice(1, -1), c]]);
        result = result.add(term.mul(eliminated.pow(rotated[0])));
      }
      if (!result.terms.length) continue;
      const common = source.variables.map((_, i) =>
        Math.min(...result.terms.map(([e]) => e[i])),
      );
      const reduced = new SparsePolynomial(
        ring,
        result.terms.map(([e, c]) => [e.map((v, i) => v - common[i]), c]),
      );
      const text = printPolynomial(
        parseIdealPolynomial(source, printPolynomial(reduced)),
      );
      if (text !== "0") relations.add(text);
    }
  }
  return [...relations];
}
function measure(id, input) {
  const t = performance.now(),
    { method, source } = chart(input);
  const trial = {
    case: id,
    method,
    sourceCharacteristic: input.characteristic,
    prime: source.characteristic,
    variables: source.variables,
    termBudget: 24000000,
  };
  try {
    if (process.argv.includes("--rational")) {
      source.characteristic = 0;
      trial.prime = null;
      trial.termBudget = 3000000;
    }
    if (process.argv.includes("--orbit")) {
      trial.method.push(
        "rotate homogenized chart consequences and cancel unit monomials",
      );
      trial.batchBudgets = [20_000_000, 4_000_000];
    }
    let proposal = source.characteristic
      ? proposeBatchedBasis(
          source,
          trial.batchBudgets?.[0] ?? trial.termBudget,
          true,
        )
      : proposeGroebner(source, trial.termBudget);
    if (process.argv.includes("--orbit")) {
      trial.firstChartRows = proposal.basis.length;
      source.polynomials = orbitRelations(input, source, proposal.basis);
      trial.orbitGenerators = source.polynomials.length;
      proposal = proposeBatchedBasis(source, trial.batchBudgets[1], true);
    }
    trial.basisRows = proposal.basis.length;
    trial.stage = source.characteristic
      ? "prime-field chart basis"
      : "rational chart basis";
    trial.dimensionBeforeLocalization = standardMonomials(
      source,
      proposal,
      512,
    ).monomials.length;
    trial.chartCheck = verifyGroebner(source, proposal).status;
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    trial.stop = e.message;
  }
  trial.elapsedMs = Math.round(performance.now() - t);
  return trial;
}

if (process.argv.includes("--one")) {
  const { id, input } = JSON.parse(readFileSync(0, "utf8"));
  console.log(JSON.stringify(measure(id, input)));
} else {
  const only = process.argv
    .find((arg) => arg.startsWith("--case="))
    ?.slice(7)
    .split(",");
  const open = new Set(
    readFileSync(new URL("./results/forward-f4.jsonl", import.meta.url), "utf8")
      .trim()
      .split("\n")
      .map((line) => JSON.parse(line).case),
  );
  for (const line of readFileSync(
    new URL("./results/comparison.jsonl", import.meta.url),
    "utf8",
  )
    .trimEnd()
    .split("\n")) {
    if (!line.includes('"family":"G"')) continue;
    const { family, index, input, mode } = JSON.parse(line),
      id = family + index;
    if (!open.has(id) || mode !== "kernel" || (only && !only.includes(id)))
      continue;
    if (
      process.argv.includes("--unit") &&
      !["G21", "G22", "G36", "G37"].includes(id)
    )
      continue;
    if (process.argv.includes("--rational") && id !== "G17") continue;
    if (process.argv.includes("--orbit") && id !== "G18") continue;
    if (
      process.argv.includes("--saturate") &&
      !["G17", "G18", "G33", "G34"].includes(id)
    )
      continue;
    const probe = spawnSync(
      process.execPath,
      [fileURLToPath(import.meta.url), ...process.argv.slice(2), "--one"],
      {
        input: JSON.stringify({ id, input }),
        encoding: "utf8",
        timeout: 120000,
        killSignal: "SIGKILL",
      },
    );
    if (probe.error?.code === "ETIMEDOUT") {
      console.log(
        JSON.stringify({
          case: id,
          method: process.argv.slice(2),
          stop: "120-second wall limit",
          elapsedMs: 120000,
        }),
      );
    } else {
      if (probe.error || probe.status !== 0)
        throw probe.error ?? Error(probe.stderr);
      process.stdout.write(probe.stdout);
    }
  }
}
