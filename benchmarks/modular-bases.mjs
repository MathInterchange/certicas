// Experimental proposals. The ordinary rational verifier decides every lift.
import { gcd } from "../prototypes/integer-factorization/math.ts";
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";
import {
  parseIdealPolynomial,
  printPolynomial,
  proposeBatchedBasis,
  proposeGroebner,
  verifyGroebner,
} from "../cas/groebner.ts";
import { SparsePolynomial, SparseRing } from "../cas/sparse.ts";
const initialPrimes = [
  1073741827, 1000000007, 1000000009, 998244353, 1004535809, 469762049,
];
function inverseMod(a, p) {
  let exponent = p - 2n,
    ans = 1n;
  while (exponent) {
    if (exponent % 2n) ans = (ans * a) % p;
    a = (a * a) % p;
    exponent /= 2n;
  }
  return ans;
}
function reconstruct(v, m) {
  let a = m,
    b = v,
    c = 0n,
    d = 1n;
  while (2n * b * b > m) {
    const k = a / b;
    [a, b] = [b, a - k * b];
    [c, d] = [d, c - k * d];
  }
  if (!d || gcd(d, m) !== 1n || 2n * d * d > m || (b - v * d) % m !== 0n)
    return;
  return d < 0n ? [-b, -d] : [b, d];
}
export function modularBasisTrial(
  source,
  {
    batched = false,
    primeLimit = 6,
    dimensionPrime,
    report = () => {},
    proposeOnly = false,
  } = {},
) {
  const run = batched
    ? proposeBatchedBasis
    : (s) => proposeGroebner(s, 24000000);
  if (source.characteristic) {
    const proposal = run(source),
      check = verifyGroebner(source, proposal);
    report({ status: check.status, reason: check.reason });
    return { proposal, check };
  }
  const strata = new Map();
  const ring = new SparseRing(source.variables, source.order);
  if (!Number.isSafeInteger(primeLimit) || primeLimit < 2 || primeLimit > 160)
    throw RangeError("Expected 2 to 160 primes");
  const primes = initialPrimes.slice(0, primeLimit);
  for (let n = 1000000011; primes.length < primeLimit; n += 2) {
    let prime = true;
    for (let i = 3; i * i <= n; i += 2)
      if (n % i === 0) {
        prime = false;
        break;
      }
    if (prime && !primes.includes(n)) primes.push(n);
  }
  for (const characteristic of primes) {
    const p = BigInt(characteristic),
      field = { ...source, characteristic };
    let basis;
    try {
      basis = run(field);
    } catch (error) {
      if (
        !(error instanceof RangeError) ||
        !error.message.includes("denominator vanishes")
      )
        throw error;
      report({ characteristic, reason: error.message });
      continue;
    }
    const ps = basis.basis
      .map((s) => parseIdealPolynomial(field, s))
      .sort((a, b) =>
        a.terms[0][0].join(",").localeCompare(b.terms[0][0].join(","), "en"),
      );
    const leading = JSON.stringify(ps.map((g) => g.terms[0][0]));
    if (!strata.has(leading))
      strata.set(leading, {
        old: ps.map(() => new Map()),
        pairs: basis.pairs,
        modulus: 1n,
      });
    const group = strata.get(leading),
      { old, pairs } = group;
    let modulus = group.modulus;
    const inverse = inverseMod(modulus % p, p);
    for (const [i, g] of ps.entries()) {
      const residues = old[i],
        fresh = new Map(g.terms.map(([e, q]) => [e.join(","), q[0]]));
      for (const monomial of new Set([...residues.keys(), ...fresh.keys()])) {
        const prev = residues.get(monomial) ?? 0n,
          delta = ((((fresh.get(monomial) ?? 0n) - prev) % p) + p) % p;
        residues.set(monomial, prev + modulus * ((delta * inverse) % p));
      }
    }
    modulus *= p;
    group.modulus = modulus;
    report({
      characteristic,
      rows: ps.length,
      bits: modulus.toString(2).length,
    });
    if (modulus === p) continue;
    const texts = [];
    for (const dict of old) {
      const entries = [];
      for (const [e, v] of dict) {
        const coefficient = reconstruct(v, modulus);
        if (!coefficient) break;
        entries.push([e.split(",").map(Number), coefficient]);
      }
      if (entries.length !== dict.size) break;
      texts.push(printPolynomial(new SparsePolynomial(ring, entries)));
    }
    if (texts.length !== old.length) {
      report({ reason: "incomplete rational reconstruction" });
      continue;
    }
    const proposal = dimensionPrime
      ? { basis: texts, pairs: [], dimensionPrime }
      : { basis: texts, pairs };
    if (proposeOnly) return { proposal };
    const check = verifyGroebner(source, proposal);
    report({ status: check.status, reason: check.reason });
    if (check.status === "proven") return { proposal, check };
    if (check.reason.includes("2048 bits")) return;
  }
}
if (
  process.argv[1] &&
  pathToFileURL(process.argv[1]).href === import.meta.url
) {
  const [id, method, count = "6"] = process.argv.slice(2);
  if (!/^G[1-9]\d*$/.test(id) || !["crt", "batch"].includes(method))
    throw Error("Expected G index and crt or batch");
  const rows = readFileSync(
    new URL("./results/comparison.jsonl", import.meta.url),
    "utf8",
  )
    .trimEnd()
    .split("\n");
  const source = rows
    .map((s) => JSON.parse(s))
    .find((r) => r.mode === "kernel" && r.family + r.index === id)?.input;
  if (!source) throw Error("Unknown G input");
  const start = performance.now(),
    report = (data) =>
      console.log(
        JSON.stringify({
          id,
          method,
          elapsedMs: Math.round(performance.now() - start),
          ...data,
        }),
      );
  try {
    modularBasisTrial(source, {
      batched: method === "batch",
      primeLimit: Number(count),
      report,
    });
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    report({ reason: e.message });
  }
}
