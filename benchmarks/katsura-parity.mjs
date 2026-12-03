// Split Katsura10 using the equations of odd convolution index. They are
// exactly linear in the odd coordinates, with coefficients in the even ones.
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { createReadStream } from "node:fs";
import { createInterface } from "node:readline";
import { performance } from "node:perf_hooks";
import assert from "node:assert/strict";
import {
  parseIdealPolynomial,
  verifyGroebner,
  proposeBatchedBasis,
  printPolynomial,
} from "../cas/groebner.ts";
import { SparsePolynomial, SparseRing } from "../cas/sparse.ts";
import { quotientCoordinates } from "./quotient-coordinates.mjs";

const data = new Map();
for await (const line of createInterface({
  input: createReadStream(
    new URL("./results/comparison.jsonl", import.meta.url),
  ),
})) {
  if (!line.includes('"family":"G"')) continue;
  const r = JSON.parse(line);
  if (r.mode === "kernel" && [1, 35].includes(r.index)) data.set(r.index, r);
}
const start = performance.now(),
  p = 1073741827n,
  cap = 24_000_000;
const small = data.get(1),
  source = data.get(35).input;
const odd = [1, 3, 5, 7, 9],
  even = [0, 2, 4, 6, 8, 10],
  ring = new SparseRing(small.input.variables, "grevlex");
const restrict = (e) => even.map((i) => e[i]);
const coefficients = [],
  restricted = [];
for (const text of source.polynomials) {
  const f = parseIdealPolynomial(source, text);
  if (f.terms.every(([e]) => odd.reduce((n, i) => n + e[i], 0) === 1)) {
    coefficients.push(
      odd.map(
        (i) =>
          new SparsePolynomial(
            ring,
            f.terms
              .filter(([e]) => e[i] === 1)
              .map(([e, c]) => [restrict(e), c]),
          ),
      ),
    );
  } else {
    restricted.push(
      new SparsePolynomial(
        ring,
        f.terms
          .filter(([e]) => odd.every((i) => !e[i]))
          .map(([e, c]) => [restrict(e), c]),
      ),
    );
  }
}
assert.deepEqual(
  restricted.map((f) => f.terms),
  small.input.polynomials.map(
    (s) => parseIdealPolynomial(small.input, s).terms,
  ),
);
assert.equal(coefficients.length, odd.length);
assert.equal(verifyGroebner(small.input, small.value).status, "proven");
const image = { ...small.input, characteristic: Number(p) };
const basis = small.value.basis.map((s) => {
  const q = parseIdealPolynomial(small.input, s),
    f = parseIdealPolynomial(image, s);
  assert.deepEqual(f.terms[0], q.terms[0]); // Monic leading term survives good reduction.
  return f;
});
let operations = 0;
function charge(n) {
  operations += n;
  if (operations > cap) throw RangeError("trial prime-field term cap");
}
const algebra = quotientCoordinates(basis, 32, p, charge);
const pivots = new Map();
for (let j = 0; j < odd.length; j++)
  for (const standard of algebra.standard) {
    const column = new Map();
    coefficients.forEach((row, i) => {
      for (const [e, [c, den]] of row[j].terms) {
        assert.equal(den, 1n);
        const normal = algebra.normal(standard.map((v, k) => v + e[k]));
        charge(normal.size);
        for (const [slot, a] of normal) {
          const index = i * algebra.dimension + slot;
          const b = ((column.get(index) ?? 0n) + c * a) % p;
          if (b) column.set(index, b);
          else column.delete(index);
        }
      }
    });
    while (column.size) {
      const j = Math.min(...column.keys()),
        c = column.get(j),
        pivot = pivots.get(j);
      if (!pivot) {
        let inv = 1n,
          base = c;
        for (let k = p - 2n; k; k >>= 1n) {
          if (k & 1n) {
            charge(1);
            inv = (inv * base) % p;
          }
          charge(1);
          base = (base * base) % p;
        }
        charge(column.size);
        for (const [k, v] of column) column.set(k, (v * inv) % p);
        pivots.set(j, column);
        break;
      }
      charge(pivot.size);
      for (const [k, a] of pivot) {
        const v = ((column.get(k) ?? 0n) - c * a) % p;
        if (v) column.set(k, v);
        else column.delete(k);
      }
    }
  }
const size = odd.length * algebra.dimension,
  full = pivots.size === size;
const result = {
  case: "G35",
  method: "odd-coordinate linear block over the even Katsura5 quotient",
  field: 0,
  prime: Number(p),
  termBudget: cap,
  operations,
  elapsedMs: Math.round(performance.now() - start),
  even,
  odd,
  quotientLength: 32,
  rank: pivots.size,
  matrixSize: size,
  stage: full
    ? "determinant is a unit on the entire rational even locus"
    : "restricted rational quotient verified; unit test inconclusive",
};

const reassemble = process.argv.includes("--reassemble");
const projector = reassemble || process.argv.includes("--projector");
if (full && (projector || process.argv.includes("--complement"))) {
  const minors = new Map();
  function determinant(columns) {
    if (!columns.length) return ring.constant(1);
    const key = columns.join(",");
    if (minors.has(key)) return minors.get(key);
    const i = odd.length - columns.length;
    let sum = ring.constant(0);
    columns.forEach((column, j) => {
      const part = determinant(columns.filter((c) => c !== column)),
        entry = coefficients[i][column];
      charge(part.terms.length * entry.terms.length);
      const term = part.mul(entry);
      sum = j % 2 ? sum.sub(term) : sum.add(term);
    });
    minors.set(key, sum);
    return sum;
  }
  const det = determinant(odd.map((_, j) => j));
  const graphRing = new SparseRing(source.variables, source.order);
  const embedEven = (f) =>
    new SparsePolynomial(
      graphRing,
      f.terms.map(([e, c]) => {
        const powers = source.variables.map(() => 0);
        even.forEach((axis, j) => (powers[axis] = e[j]));
        return [powers, c];
      }),
    );
  const expanded = embedEven(det);
  result.determinantTerms = expanded.terms.length;
  if (projector) {
    const terms = (f) =>
      f.terms.map(([e, [a, b]]) => [e, String(a), String(b)]);
    const run = spawnSync(
      "python3",
      [fileURLToPath(new URL("./katsura-projector.py", import.meta.url))],
      {
        input: JSON.stringify({
          basis: small.value.basis.map((s) =>
            terms(parseIdealPolynomial(small.input, s)),
          ),
          standard: algebra.standard,
          determinant: terms(det),
          budget: cap - operations,
        }),
        encoding: "utf8",
        timeout: 100000,
      },
    );
    if (run.error || run.status !== 0) throw run.error ?? Error(run.stderr);
    result.projector = JSON.parse(run.stdout);
    if (reassemble && result.projector.identity) {
      // Work modulo the common linear equation. Comaximal component ideals
      // intersect in their product, including scheme multiplicities.
      charge(result.projector.operations);
      const left = [
        ...odd.map((i) => graphRing.generator(source.variables[i])),
        ...restricted.slice(0, -1).map(embedEven),
      ];
      const original = source.polynomials.map(
        (s) =>
          new SparsePolynomial(
            graphRing,
            parseIdealPolynomial(source, s).terms,
          ),
      );
      const linear = original.pop();
      assert.equal(
        Math.max(...linear.terms.map(([e]) => e.reduce((a, b) => a + b))),
        1,
      );
      const right = [...original, expanded];
      const products = [printPolynomial(linear)];
      for (const a of left)
        for (const b of right) {
          charge(a.terms.length * b.terms.length);
          products.push(printPolynomial(a.mul(b)));
        }
      result.reassembly = {
        intersectionGenerators: products.length,
        budget: cap - operations,
      };
      try {
        const image = {
          ...source,
          characteristic: Number(p),
          polynomials: products,
        };
        result.reassembly.modularRows = proposeBatchedBasis(
          image,
          cap - operations,
          true,
        ).basis.length;
      } catch (e) {
        if (!(e instanceof RangeError)) throw e;
        result.reassembly.stop = e.message;
      }
    }
  } else {
    result.complementBudget = cap - operations;
    try {
      const proposal = proposeBatchedBasis(
        {
          ...source,
          characteristic: Number(p),
          polynomials: [...source.polynomials, printPolynomial(expanded)],
        },
        result.complementBudget,
        true,
      );
      result.complementRows = proposal.basis.length;
    } catch (e) {
      if (!(e instanceof RangeError)) throw e;
      result.stop = e.message;
    }
  }
}
result.elapsedMs = Math.round(performance.now() - start);
console.log(JSON.stringify(result));
