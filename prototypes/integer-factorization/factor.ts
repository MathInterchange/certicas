import { primesTo, perfectPowerFactor, probablePrime } from "./math.js";
import { ecm } from "./ecm.js";
import { siqs, type Stats, type Sieve } from "./siqs.js";

export interface Split {
  factor: bigint;
  cofactor: bigint;
  method: string;
  stats: Stats;
}
/** Find one proper divisor. The return value certifies a split, not primality. */
export async function split(
  n: bigint,
  sieve?: Sieve,
): Promise<Split | undefined> {
  if (n < 2n) throw RangeError("Expected an integer >= 2");
  const stats: Stats = {
    polynomials: 0,
    relations: 0,
    candidates: 0,
    sieveMs: 0,
  };
  function result(d: bigint, method: string): Split {
    if (d <= 1n || d >= n || n % d) throw Error("Invalid divisor");
    return { factor: d, cofactor: n / d, method, stats };
  }
  for (const p of primesTo(1000)) {
    const d = BigInt(p);
    if (n === d) return;
    if (n % d === 0n) return result(d, "trial");
  }
  if (probablePrime(n)) return;
  const root = perfectPowerFactor(n);
  if (root) return result(root, "perfect power");
  const curve = ecm(n, 2000, 8);
  if (curve) return result(curve, "ECM stage 1");
  const d = await siqs(n, stats, sieve);
  if (d) return result(d, "SIQS");
}

export interface Decomposition {
  factors: { p: bigint; exponent: number; primality: "prime" | "probable" }[];
  unresolved: bigint[];
  splits: Split[];
}
/** Recursive natural-number factorization. One is the empty product.
 * Fixed Miller–Rabin bases used here are deterministic below 2^64.
 * Larger positive results are explicitly marked probable.
 */
export async function factorNatural(
  n: bigint,
  sieve?: Sieve,
): Promise<Decomposition> {
  if (n < 1n)
    throw RangeError("Factorization requires a positive natural number");
  const todo = [n],
    found = new Map<bigint, number>(),
    unresolved: bigint[] = [],
    splits: Split[] = [];
  while (todo.length) {
    const value = todo.pop()!;
    if (value === 1n) continue;
    if (probablePrime(value)) {
      found.set(value, (found.get(value) ?? 0) + 1);
      continue;
    }
    const part = await split(value, sieve);
    if (!part) {
      unresolved.push(value);
      continue;
    }
    splits.push(part);
    todo.push(part.factor, part.cofactor);
  }
  const factors: Decomposition["factors"] = [...found.entries()]
    .sort(([a], [b]) => (a < b ? -1 : 1))
    .map(([p, exponent]) => ({
      p,
      exponent,
      primality: p < 2n ** 64n ? "prime" : "probable",
    }));
  const product =
    factors.reduce((a, { p, exponent }) => a * p ** BigInt(exponent), 1n) *
    unresolved.reduce((a, b) => a * b, 1n);
  if (product !== n) throw Error("Factor product does not reproduce input");
  return { factors, unresolved, splits };
}
