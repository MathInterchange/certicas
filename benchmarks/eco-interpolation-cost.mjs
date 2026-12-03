import { quotientCoordinates } from "./quotient-coordinates.mjs";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { SparsePolynomial } from "../cas/sparse.ts";
import { interpolateQuotient } from "../cas/eco-quotient.ts";
const merge = process.argv.find((a) => a.startsWith("--merge="))?.slice(8);
if (merge && !["balanced", "incremental"].includes(merge))
  throw Error("Unknown quotient merge order");
const quotientUnion =
  Boolean(merge) || process.argv.includes("--quotient-union");
const split = quotientUnion || process.argv.includes("--components");
const capArg = process.argv.find((a) => a.startsWith("--block-size="));
const blockSize = capArg ? Number(capArg.slice(13)) : Infinity;
if (
  capArg &&
  (!Number.isSafeInteger(blockSize) || blockSize < 2 || !quotientUnion)
)
  throw Error("Expected a quotient-union block size of at least two");
const control = process.argv.includes("--control");
if (control && !merge)
  throw Error("Select a block merge for the direct comparison");
for (const [id, s] of control
  ? [["Eco6 control", 5]]
  : [
      ["G36", 10],
      ["G37", 11],
    ]) {
  const started = performance.now(),
    dimension = 2 ** (s - 1);
  const input = JSON.parse(
    execFileSync(
      process.env.WAVE_PYTHON ?? "python3",
      [
        "-B",
        fileURLToPath(new URL("./eco-order-trial.py", import.meta.url)),
        "--points",
        String(s),
        ...(split ? ["--components"] : []),
      ],
      { encoding: "utf8", timeout: 120000 },
    ),
  );
  const p = BigInt(input.p),
    pts = input.points.map(([v, width, flips]) => [
      v.map((e) => e.map(BigInt)),
      width,
      flips,
    ]);
  let operations = 0,
    columns = 0,
    degree = 0;
  const charge = (n) => {
    operations += n;
    if (operations > 24_000_000)
      throw RangeError("prime-field term-operation budget exhausted");
  };
  const trial = {
    case: id,
    method: "grevlex interpolation in the reciprocal-factor algebra",
    prime: input.p,
    dimension,
    termBudget: 24_000_000,
  };
  try {
    const names = Array.from({ length: s + 1 }, (_, j) => "x" + j);
    function interpolate(pts) {
      const cache = new Map();
      function evaluate(e) {
        const key = e.join(",");
        let v = cache.get(key);
        if (v) return v;
        const j = e.findIndex((x) => x > 0);
        if (j < 0) v = pts.map(() => [1n, 0n]);
        else {
          const prev = evaluate(e.map((k, i) => k - Number(i === j)));
          charge(4 * pts.length);
          v = pts.map(([coords], i) => {
            const [a, b] = prev[i],
              [c, d] = coords[j];
            return [(a * c - b * d) % p, (a * d + b * c) % p];
          });
        }
        cache.set(key, v);
        return v;
      }
      return interpolateQuotient(
        names,
        p,
        pts.reduce((sum, [, width]) => sum + width, 0),
        (e) => {
          degree = e.reduce((a, b) => a + b, 0);
          columns++;
          const v = evaluate(e);
          return pts.flatMap(([, w], i) => v[i].slice(0, w));
        },
        charge,
        (a) => [a, 1n],
      );
    }
    const components = [];
    if (split) {
      trial.method =
        "grevlex interpolation by reciprocal-root flip count, then union";
      if (quotientUnion)
        trial.method =
          "reciprocal-root components combined in standard monomial coordinates";
      const blocks = Map.groupBy(pts, (entry) => entry[2]);
      trial.components = [];
      const pieces = [];
      for (const [flips, points] of blocks) {
        let dimension = 0,
          group = [];
        for (const point of points) {
          if (dimension + point[1] > blockSize) {
            pieces.push([flips, group]);
            group = [];
            dimension = 0;
          }
          group.push(point);
          dimension += point[1];
        }
        pieces.push([flips, group]);
      }
      if (capArg) trial.maxBlockDimension = blockSize;
      for (const [flips, block] of pieces.sort(
        (a, b) => a[1].length - b[1].length,
      )) {
        trial.currentComponent = flips;
        const before = operations;
        const rows = interpolate(block);
        if (quotientUnion)
          components.push(
            quotientCoordinates(
              rows,
              block.reduce((sum, [, w]) => sum + w, 0),
              p,
              charge,
            ),
          );
        trial.components.push({
          flips,
          dimension: block.reduce((sum, [, w]) => sum + w, 0),
          rows: rows.length,
          operations: operations - before,
        });
      }
      delete trial.currentComponent;
    }
    components.sort((a, b) => b.dimension - a.dimension);
    if (merge) {
      trial.method = "block FGLM via normal-form differences";
      trial.mergeOrder = merge;
      trial.merges = [];
      while (components.length > 1) {
        components.sort((a, b) => a.dimension - b.dimension);
        const right = components.shift(),
          left = merge === "balanced" ? components.shift() : components.pop();
        const stage = {
          left: left.dimension,
          right: right.dimension,
          columns: 0,
        };
        trial.merges.push(stage);
        const before = operations;
        try {
          const basis = mergeQuotients(left, right, p, charge, () => {
            columns++;
            stage.columns++;
          });
          const union = quotientCoordinates(
            basis,
            left.dimension + right.dimension,
            p,
            charge,
          );
          stage.rows = basis.length;
          components.push(union);
        } finally {
          stage.operations = Math.min(operations, trial.termBudget) - before;
        }
      }
      trial.chartRows = components[0].basis.length;
      if (control) {
        const canonical = (basis) =>
          basis
            .map((f) =>
              f.terms
                .map(([e, [a, b]]) => {
                  if (b !== 1n)
                    throw Error("Expected prime-field coefficients");
                  return e.join(",") + ":" + (((a % p) + p) % p);
                })
                .join("/"),
            )
            .sort();
        const reference = canonical(interpolate(pts)),
          merged = canonical(components[0].basis);
        if (
          reference.length !== merged.length ||
          reference.some((r, i) => r !== merged[i])
        )
          throw Error(
            "Block union differs from interpolation on the full control set",
          );
        trial.check = "identical to direct interpolation on all control points";
      }
    } else {
      const basis = quotientUnion
        ? interpolateQuotient(
            names,
            p,
            dimension,
            (e) => {
              degree = e.reduce((a, b) => a + b, 0);
              columns++;
              return components.flatMap((c) => c.column(e));
            },
            charge,
            (a) => [a, 1n],
          )
        : interpolate(pts);
      trial.chartRows = basis.length;
    }
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    trial.stop = e.message;
  }
  console.log(
    JSON.stringify({
      ...trial,
      columns,
      degree,
      charged: Math.min(operations, trial.termBudget),
      elapsedMs: Math.round(performance.now() - started),
    }),
  );
}

// In the union, every standard monomial of A is still standard. Only process
// the border of I(A). Each candidate m - NF_A(m) already vanishes on A;
// independence and dependencies of these differences can be tested just on B.
function mergeQuotients(left, right, prime, charge, visit) {
  const ring = left.basis[0].ring;
  const queue = left.basis.map((f) => f.terms[0][0]);
  const seen = new Set(queue.map((e) => e.join(",")));
  const extra = [],
    leaders = [],
    basis = [],
    pivots = new Map();
  function add(row, other, scale) {
    charge(other.size);
    for (const [j, c] of other) {
      const v = ((row.get(j) ?? 0n) + scale * c) % prime;
      if (v) row.set(j, v);
      else row.delete(j);
    }
  }
  function scale(row, c) {
    charge(row.size);
    for (const [j, v] of row) row.set(j, (v * c) % prime);
  }
  function inverse(c) {
    let u = 1n;
    for (let n = prime - 2n; n; n >>= 1n) {
      if (n & 1n) {
        charge(1);
        u = (u * c) % prime;
      }
      charge(1);
      c = (c * c) % prime;
    }
    return u;
  }
  function compare(a, b) {
    const d = a.reduce((s, v, i) => s + b[i] - v, 0);
    if (d) return d;
    for (let j = a.length - 1; j >= 0; j--)
      if (a[j] !== b[j]) return a[j] - b[j];
    return 0;
  }
  while (queue.length) {
    queue.sort(compare);
    const m = queue.pop();
    if (leaders.some((h) => h.every((v, i) => v <= m[i]))) continue;
    visit();
    const normal = left.normal(m),
      residual = new Map(right.normal(m));
    for (const [i, c] of normal)
      add(residual, right.normal(left.standard[i]), -c);
    const index = extra.length,
      coefficients = new Map([[index, 1n]]);
    while (residual.size) {
      const j = Math.min(...residual.keys()),
        c = residual.get(j),
        pivot = pivots.get(j);
      if (!pivot) {
        const u = inverse(c);
        scale(residual, u);
        scale(coefficients, u);
        pivots.set(j, { residual, coefficients });
        break;
      }
      add(residual, pivot.residual, -c);
      add(coefficients, pivot.coefficients, -c);
    }
    if (residual.size) {
      extra.push({ m, normal });
      for (let j = 0; j < m.length; j++) {
        const next = m.map((v, i) => v + Number(i === j)),
          key = next.join(",");
        if (!seen.has(key)) {
          seen.add(key);
          queue.push(next);
        }
      }
    } else {
      const terms = [],
        old = new Map();
      for (const [i, c] of coefficients) {
        const entry = i === index ? { m, normal } : extra[i];
        terms.push([entry.m, [c, 1n]]);
        add(old, entry.normal, -c);
      }
      for (const [i, c] of old) terms.push([left.standard[i], [c, 1n]]);
      basis.push(new SparsePolynomial(ring, terms));
      leaders.push(m);
    }
  }
  if (extra.length !== right.dimension)
    throw Error("Quotient dimensions fail additivity");
  return basis;
}
