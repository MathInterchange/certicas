import { gcd } from "../prototypes/integer-factorization/math.ts";
import {
  times,
  plus,
  zero,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
// Remove common row content to limit integer growth while preserving every
// solution of the simultaneous linear systems for the right-hand sides.
function primitive(row: bigint[]) {
  let g = 0n;
  for (const x of row) {
    g = gcd(g, x);
    if (g === 1n) return row;
  }
  return g > 1n ? row.map((x) => x / g) : row;
}
function clear(row: Rational[]) {
  const d = row.reduce((d, [, v]) => (d / gcd(d, v)) * v, 1n);
  return primitive(row.map(([n, v]) => n * (d / v)));
}
export function solveRationalColumns(rows: Rational[][], size: number) {
  const m = rows.map(clear);
  for (let col = 0; col < size; col++) {
    const j = m.findIndex((r, i) => i >= col && r[col] !== 0n);
    if (j < 0) return;
    [m[col], m[j]] = [m[j], m[col]];
    const pivot = m[col][col];
    for (let i = col + 1; i < size; i++) {
      const v = m[i][col];
      if (!v) continue;
      const d = gcd(v, pivot);
      m[i] = primitive(
        m[i].map((c, k) => (pivot / d) * c - (v / d) * m[col][k]),
      );
    }
  }
  return Array.from({ length: m[0].length - size }, (_, k) => {
    const x: Rational[] = Array(size).fill(zero);
    for (let i = size - 1; i >= 0; i--) {
      let v: Rational = [m[i][size + k], 1n];
      for (let j = i + 1; j < size; j++)
        if (m[i][j] && x[j][0]) v = plus(v, times([-m[i][j], 1n], x[j]));
      x[i] = times(v, rational(1n, m[i][i]));
    }
    return x;
  });
}
