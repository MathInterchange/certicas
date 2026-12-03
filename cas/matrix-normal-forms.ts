import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import { bareiss } from "./elimination.ts";
import { scalar } from "./local-limits.ts";
import {
  numberValue,
  splitRationalRoots,
  type Formula,
} from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import { gcd } from "../prototypes/integer-factorization/dist/math.js";
import {
  format,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
function rationalRows(raw: unknown) {
  if (
    !Array.isArray(raw) ||
    !raw.length ||
    raw.length > 6 ||
    !Array.isArray(raw[0]) ||
    !raw[0].length ||
    raw[0].length > 6
  )
    return;
  const rows: Rational[][] = [];
  for (const row of raw) {
    if (!Array.isArray(row) || row.length !== raw[0].length) return;
    const cs = row.map((x) => scalar(translate(x)));
    if (!cs.every((q): q is Rational => q !== undefined)) return;
    rows.push(cs);
  }
  return rows;
}
function submitted(v: unknown) {
  if (
    !Array.isArray(v) ||
    v[0] !== "List" ||
    !v.slice(1).every((row) => Array.isArray(row) && row[0] === "List")
  )
    return;
  return rationalRows(v.slice(1).map((row) => row.slice(1)));
}
const matrix = (a: Formula[][]): Formula => [
  "List",
  ...a.map((row): Formula => ["List", ...row]),
];
function selections(n: number, k: number) {
  const result: number[][] = [];
  function add(prefix: number[], start: number) {
    if (prefix.length === k) {
      result.push(prefix);
      return;
    }
    for (let i = start; i <= n - (k - prefix.length); i++)
      add([...prefix, i], i + 1);
  }
  add([], 0);
  return result;
}
function smith(source: Rational[][]) {
  if (source.some((row) => row.some((q) => q[1] !== 1n))) return;
  const m = source.length,
    n = source[0].length,
    R = new SparseRing(["T"], "lex"),
    A = source.map((row) => row.map((q) => R.constant(q[0])));
  let prev = 1n;
  const factors: bigint[] = [],
    divisors: string[] = [],
    minorCounts: number[] = [];
  for (let k = 1; k <= Math.min(m, n); k++) {
    let g = 0n,
      count = 0;
    for (const rows of selections(m, k))
      for (const cols of selections(n, k)) {
        const d =
          bareiss(
            rows.map((i) => cols.map((j) => A[i][j])),
            R,
          ).terms[0]?.[1][0] ?? 0n;
        g = gcd(g, d);
        count++;
      }
    divisors.push(String(g));
    minorCounts.push(count);
    if (g === 0n) break;
    if (g % prev !== 0n) throw Error("Nonintegral Smith invariant");
    factors.push(g / prev);
    prev = g;
  }
  const value = matrix(
    A.map((row, i) =>
      row.map((_, j) => numberValue([i === j ? (factors[i] ?? 0n) : 0n, 1n])),
    ),
  );
  function assess(raw: unknown): Verdict {
    const D = submitted(raw);
    if (
      !D ||
      D.length !== m ||
      D[0].length !== n ||
      D.some((row, i) =>
        row.some((v, j) => v[1] !== 1n || (i !== j && v[0] !== 0n)),
      )
    )
      return {
        status: "unchecked",
        reason:
          "The submitted matrix has an unresolved integer diagonal or shape.",
        open: ["integer_diagonal_form"],
      };
    let product = 1n,
      last = 1n;
    for (let i = 0; i < Math.min(m, n); i++) {
      const v = D[i][i][0];
      product *= v;
      if (
        v < 0n ||
        (last === 0n ? v !== 0n : v % last !== 0n) ||
        String(product) !== (divisors[i] ?? "0")
      )
        return {
          status: "unchecked",
          reason:
            "The diagonal fails the invariant-factor divisibility chain or a determinantal divisor.",
          open: ["smith_determinantal_divisors"],
        };
      last = v;
    }
    return {
      status: "proven",
      reason:
        "Every nonzero diagonal element is a positive integer dividing the next. The successive diagonal products agree with the gcds of all minors of each order up to the rank and the first vanishing order. Determinantal divisors classify integral Smith normal form.",
      artifact: {
        ring: "integers",
        rank: factors.length,
        determinantalDivisors: divisors,
        minorsChecked: minorCounts,
      },
    };
  }
  return { value, assess };
}
// Rank by fraction-free row operations over Q. All entries here are constants.
function rank(matrix: SparsePolynomial[][]) {
  const a = matrix.map((row) => row.slice());
  let row = 0;
  for (let j = 0; j < a[0].length && row < a.length; j++) {
    const pivot = a.findIndex((r, i) => i >= row && r[j].terms.length !== 0);
    if (pivot < 0) continue;
    [a[row], a[pivot]] = [a[pivot], a[row]];
    for (let i = row + 1; i < a.length; i++) {
      const c = a[i][j];
      if (!c.terms.length) continue;
      for (let k = j + 1; k < a[i].length; k++)
        a[i][k] = a[i][k].mul(a[row][j]).sub(a[row][k].mul(c));
      a[i][j] = c.ring.constant(0);
    }
    row++;
  }
  return row;
}
function jordan(rows: Rational[][]) {
  const n = rows.length;
  if (rows[0].length !== n) return;
  const R = new SparseRing(["T"], "lex"),
    T = R.generator("T"),
    Z = R.constant(0);
  const A = rows.map((row) => row.map((q) => R.constant(format(q))));
  const char = bareiss(
    A.map((row, i) => row.map((v, j) => (i === j ? T : Z).sub(v))),
    R,
  );
  const cs: Rational[] = Array(n + 1).fill(zero);
  for (const [[j], c] of char.terms) cs[j] = c;
  const { roots, rest } = splitRationalRoots(cs);
  if (rest.length !== 1) return;
  const product = (a: SparsePolynomial[][], b: SparsePolynomial[][]) =>
    a.map((row) =>
      row.map((_, j) => row.reduce((s, v, k) => s.add(v.mul(b[k][j])), Z)),
    );
  const blocks: { eigenvalue: Rational; size: number }[] = [],
    nullities: Record<string, number[]> = {};
  for (const lambda of roots) {
    const v = R.constant(format(lambda)),
      M = A.map((row, i) => row.map((a, j) => (i === j ? a.sub(v) : a)));
    const dims = [0];
    let power = M;
    for (let k = 1; k <= n; k++) {
      const d = n - rank(power);
      dims.push(d);
      if (d === n || d === dims[k - 1] || k === n) break;
      power = product(power, M);
    }
    nullities[format(lambda)] = dims.slice(1);
    for (let k = 1; k < dims.length; k++) {
      const next = dims[k + 1] ?? dims[k],
        count = 2 * dims[k] - dims[k - 1] - next;
      for (let b = 0; b < count; b++)
        blocks.push({ eigenvalue: lambda, size: k });
    }
  }
  if (blocks.reduce((s, b) => s + b.size, 0) !== n) return;
  const J: Formula[][] = Array.from({ length: n }, () => Array(n).fill(0));
  let start = 0;
  for (const { eigenvalue, size } of blocks) {
    for (let k = 0; k < size; k++) {
      J[start + k][start + k] = numberValue(eigenvalue);
      if (k + 1 < size) J[start + k][start + k + 1] = 1;
    }
    start += size;
  }
  const key = (q: Rational, k: number) => format(q) + "#" + k,
    expected = blocks.map((b) => key(b.eigenvalue, b.size)).sort();
  function assess(raw: unknown): Verdict {
    const m = submitted(raw),
      open = (id: string): Verdict => ({
        status: "unchecked",
        reason:
          "The submitted matrix leaves an eigenvalue or Jordan block condition open.",
        open: [id],
      });
    if (!m || m.length !== n || m[0].length !== n)
      return open("square_matrix_shape");
    const keys: string[] = [];
    let size = 1;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++)
        if (j !== i && j !== i + 1 && m[i][j][0])
          return open("canonical_jordan_blocks");
      if (i + 1 < n && m[i][i + 1][0]) {
        if (
          format(m[i][i + 1]) !== "1" ||
          format(m[i][i]) !== format(m[i + 1][i + 1])
        )
          return open("jordan_superdiagonal");
        size++;
      } else {
        keys.push(key(m[i][i], size));
        size = 1;
      }
    }
    if (JSON.stringify(keys.sort()) !== JSON.stringify(expected))
      return open("generalized_eigenspace_dimensions");
    return {
      status: "proven",
      reason:
        "The characteristic polynomial splits into the reported rational eigenvalues. The increase of nullity from power k−1 to k of A−λI counts blocks of size at least k. The submitted Jordan matrix has precisely the resulting blocks.",
      artifact: {
        characteristicPolynomial: cs.map(format),
        nullities,
        blocks: blocks.map((b) => ({
          eigenvalue: format(b.eigenvalue),
          size: b.size,
        })),
      },
    };
  }
  return { value: matrix(J), assess };
}
export function normalFormRequest(source: Record<string, unknown>) {
  if (
    source.command !== null ||
    Object.keys(source).some(
      (k) => !["command", "recipe", "unsupported"].includes(k),
    )
  )
    return;
  const recipe = source.recipe as Record<string, unknown> | undefined;
  if (
    recipe?.kind === "jordan_form" &&
    Object.keys(recipe).every((k) => ["kind", "matrix"].includes(k))
  ) {
    const rows = rationalRows(recipe.matrix);
    return rows && jordan(rows);
  }
  if (
    !recipe ||
    recipe.kind !== "smith_normal_form" ||
    recipe.ring !== "integers" ||
    Object.keys(recipe).some((k) => !["kind", "matrix", "ring"].includes(k))
  )
    return;
  const rows = rationalRows(recipe.matrix);
  if (rows) return smith(rows);
}
