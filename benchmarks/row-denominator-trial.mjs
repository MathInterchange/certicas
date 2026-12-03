// A row of a rational reduced basis often shares a denominator. Recover it
// from the easy entries before lifting numerators of the other entries.
import { readFileSync } from "node:fs";
import {
  parseIdealPolynomial,
  proposeBatchedBasis,
  printPolynomial,
  verifyGroebner,
} from "../cas/groebner.ts";
import { SparsePolynomial, SparseRing } from "../cas/sparse.ts";
import { gcd } from "../prototypes/integer-factorization/math.ts";
const rows = readFileSync(
  new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
)
  .trimEnd()
  .split("\n");
const source = rows
  .map(JSON.parse)
  .find((r) => r.mode === "kernel" && r.family === "G" && r.index === 29).input;
const ring = new SparseRing(source.variables, source.order),
  cap = (1n << 2048n) - 1n;
function inverse(v, p) {
  let a = v,
    b = p,
    c = 1n,
    d = 0n;
  while (b) {
    const k = a / b;
    [a, b] = [b, a % b];
    [c, d] = [d, c - k * d];
  }
  return ((c % p) + p) % p;
}
function rational(v, m) {
  let a = m,
    b = v,
    c = 0n,
    d = 1n;
  while (b && b > m / 2n / b) {
    const k = a / b;
    [a, b] = [b, a % b];
    [c, d] = [d, c - k * d];
  }
  const D = d < 0n ? -d : d;
  if (!D || D > m / 2n / D || gcd(D, m) !== 1n) return;
  return D;
}
// Compute a modular product without constructing a 4096-bit integer.
function product(x, y, m) {
  let s = 0n;
  const add = (a, b) => (a >= m - b ? a - (m - b) : a + b);
  while (y) {
    if (y & 1n) s = add(s, x);
    x = add(x, x);
    y >>= 1n;
  }
  return s;
}
let M = 1n,
  accum = new Map(),
  count = 0,
  candidate,
  started = performance.now();
for (let prime = 1000000007; M <= cap; prime += 2) {
  let isPrime = true;
  for (let i = 3; i * i <= prime; i += 2)
    if (prime % i === 0) {
      isPrime = false;
      break;
    }
  if (!isPrime) continue;
  const p = BigInt(prime),
    field = { ...source, characteristic: prime };
  const trial = proposeBatchedBasis(field);
  const modular = new Map(
    trial.basis.map((s) => {
      const f = parseIdealPolynomial(field, s);
      return [
        f.terms[0][0].join(","),
        new Map(f.terms.map(([e, c]) => [e.join(","), c[0]])),
      ];
    }),
  );
  if (
    count &&
    ([...modular.keys()].some((k) => !accum.has(k)) ||
      modular.size !== accum.size)
  )
    continue;
  if (candidate) {
    const match = candidate.every((s) => {
      const f = parseIdealPolynomial(field, s),
        other = modular.get(f.terms[0][0].join(","));
      return (
        other?.size === f.terms.length &&
        f.terms.every(([e, c]) => other.get(e.join(",")) === c[0])
      );
    });
    if (match) {
      const check = verifyGroebner(source, {
        basis: candidate,
        pairs: [],
        dimensionPrime: 1073741827,
      });
      console.log(
        JSON.stringify({
          case: "G29",
          primes: count,
          modulusBits: M.toString(2).length,
          freshPrime: prime,
          elapsedMs: Math.round(performance.now() - started),
          rows: candidate.length,
          check: check.status,
          reason: check.reason,
        }),
      );
      break;
    }
  }
  if (M > cap / p) {
    console.log(
      JSON.stringify({
        case: "G29",
        primes: count,
        modulusBits: M.toString(2).length,
        elapsedMs: Math.round(performance.now() - started),
        stop: "no stable rational lift within 2048 bits",
      }),
    );
    break;
  }
  const inv = inverse(M % p, p);
  for (const [lead, f] of modular) {
    const prior = accum.get(lead) ?? new Map();
    for (const k of new Set([...prior.keys(), ...f.keys()])) {
      const prev = prior.get(k) ?? 0n;
      const delta = ((((f.get(k) ?? 0n) - prev) % p) + p) % p;
      prior.set(k, prev + M * ((delta * inv) % p));
    }
    accum.set(lead, prior);
  }
  M *= p;
  count++;
  // Reconstruct near the expected height and use an unused prime as a filter.
  if (count < 42 || count % 4 !== 0) {
    candidate = undefined;
    continue;
  }
  candidate = [];
  for (const row of accum.values()) {
    let D = 1n;
    const entries = [];
    // Genuine denominators recur across a row. Spurious small fractions
    // would poison their lcm, so retain common divisors first.
    const ds = new Map();
    for (const v of row.values()) {
      const q = rational(v, M);
      if (q) ds.set(q, (ds.get(q) ?? 0) + 1);
    }
    for (const [q, n] of [...ds].sort((a, b) => b[1] - a[1])) {
      if (n < 2) continue;
      const t = q / gcd(q, D);
      if (t > cap / D) continue;
      const d = D * t;
      if (d.toString(2).length < 1200) D = d;
    }
    for (const [k, v] of row) {
      let u = product(v, D, M);
      if (u > M / 2n) u -= M;
      entries.push([k.split(",").map(Number), [u, D]]);
    }
    candidate.push(printPolynomial(new SparsePolynomial(ring, entries)));
  }
}
