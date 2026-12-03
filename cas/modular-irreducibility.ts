import type { SparsePolynomial } from "./sparse.ts";

const primes = [2, 3, 5, 7];
const residue = (v: number, p: number) => ((v % p) + p) % p;

function irreducibleMonic(f: number[], p: number) {
  const degree = f.length - 1;
  for (let d = 1; 2 * d <= degree; d++) {
    for (let digits = 0; digits < p ** d; digits++) {
      let code = digits;
      const divisor = [];
      for (let i = 0; i < d; i++) {
        divisor.push(code % p);
        code = Math.floor(code / p);
      }
      const remainder = [...f];
      for (let k = degree; k >= d; k--) {
        const leading = remainder[k];
        for (let j = 0; j < d; j++)
          remainder[k - d + j] = residue(
            remainder[k - d + j] - leading * divisor[j],
            p,
          );
      }
      if (remainder.slice(0, d).every((c) => c === 0)) return false;
    }
  }
  return true;
}

// A constant leading coefficient makes the polynomial monic over the
// remaining variables. Every nontrivial rational factorization then
// specializes with both main-variable degrees preserved (Gauss's lemma).
export function modularIrreducibility(f: SparsePolynomial): string | undefined {
  for (const [axis, name] of f.ring.variables.entries()) {
    const degree = Math.max(...f.terms.map(([e]) => e[axis]));
    if (degree < 2 || degree > 6) continue;
    const top = f.terms.filter(([e]) => e[axis] === degree);
    if (top.length !== 1 || top[0][0].some((e, i) => i !== axis && e !== 0))
      continue;
    const [a, b] = top[0][1];
    const monic = f.scale([b, a]);
    for (const p of primes) {
      const P = BigInt(p);
      const coefficients: number[] = [];
      for (const [, [n, d]] of monic.terms) {
        const inverse = Array.from({ length: p - 1 }, (_, i) => i + 1).find(
          (k) => (Number(d % P) * k) % p === 1,
        );
        if (inverse === undefined) break;
        coefficients.push(residue(Number(n % P) * inverse, p));
      }
      if (coefficients.length !== monic.terms.length) continue;
      const other = f.ring.variables.filter((_, i) => i !== axis);
      for (let seed = 0; seed < Math.min(24, p ** other.length); seed++) {
        let code = seed;
        const point = f.ring.variables.map((_, i) => {
          if (i === axis) return 0;
          const v = code % p;
          code = Math.floor(code / p);
          return v;
        });
        const specialized = Array(degree + 1).fill(0);
        for (const [i, [powers]] of monic.terms.entries()) {
          let c = coefficients[i];
          for (const [j, e] of powers.entries()) {
            if (axis === j) continue;
            c = (c * Number(BigInt(point[j]) ** BigInt(e) % P)) % p;
          }
          specialized[powers[axis]] = (specialized[powers[axis]] + c) % p;
        }
        if (irreducibleMonic(specialized, p)) {
          const assignment = Object.fromEntries(
            f.ring.variables.flatMap((v, i) =>
              i === axis ? [] : [[v, point[i]]],
            ),
          );
          return (
            "monic in " +
            name +
            ", specialization " +
            JSON.stringify(assignment) +
            " modulo " +
            p +
            " has coefficients " +
            JSON.stringify(specialized) +
            " and no monic divisor of degree 1 through " +
            Math.floor(degree / 2)
          );
        }
      }
    }
  }
}
