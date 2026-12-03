import certificates from "../prototypes/integer-factorization/certificates.json" with { type: "json" };
import {
  power,
  gcd,
  primesTo,
  probablePrime,
} from "../prototypes/integer-factorization/dist/math.js";
import { factorNatural } from "../prototypes/integer-factorization/dist/factor.js";

type Certificate = { a: string; p_minus_one: Record<string, number> };
const table: Record<string, Certificate | Record<string, never>> = certificates;
export type PrimePower = readonly [string, number];
export type IntegerValue = { factors: PrimePower[]; unresolved: string[] };

const trialPrimes = primesTo(20000);
function proposeLucas(p: bigint): Certificate | undefined {
  if (p >= 1n << 96n || !probablePrime(p)) return;
  let m = p - 1n;
  const factors: Record<string, number> = {};
  for (const d of trialPrimes) {
    const q = BigInt(d);
    if (q * q > m) break;
    while (m % q === 0n) {
      const key = String(q);
      factors[key] = (factors[key] ?? 0) + 1;
      m /= q;
    }
  }
  if (m > 1n) {
    if (!probablePrime(m)) return;
    factors[String(m)] = 1;
  }
  const primes = Object.keys(factors).map(BigInt);
  for (let a = 2n; a <= 64n && a < p; a++) {
    if (
      power(a, p - 1n, p) === 1n &&
      primes.every((q) => gcd(power(a, (p - 1n) / q, p) - 1n, p) === 1n)
    )
      return { a: String(a), p_minus_one: factors };
  }
}
function primeEvidence(
  p: bigint,
  used: Map<string, unknown>,
): "prime" | "composite" | "open" {
  const key = String(p);
  if (used.has(key)) return "prime";
  if (p === 2n) {
    used.set(key, "base case");
    return "prime";
  }
  const stored = Object.hasOwn(table, key) ? table[key] : undefined;
  const cert = stored ?? (p > 100001n * 100001n ? proposeLucas(p) : undefined);
  if (cert && cert.p_minus_one) {
    const witness = BigInt(cert.a);
    let product = 1n;
    if (witness < 2n || witness >= p) throw Error("Invalid Lucas witness");
    for (const [factor, exponent] of Object.entries(cert.p_minus_one)) {
      const q = BigInt(factor);
      if (
        q < 2n ||
        q >= p ||
        !Number.isSafeInteger(exponent) ||
        exponent < 1 ||
        gcd(power(witness, (p - 1n) / q, p) - 1n, p) !== 1n
      )
        throw Error("Invalid Lucas certificate");
      if (primeEvidence(q, used) !== "prime") {
        if (stored) throw Error("Invalid Lucas prime factor");
        return "open";
      }
      product *= q ** BigInt(exponent);
    }
    if (product !== p - 1n || power(witness, p - 1n, p) !== 1n)
      throw Error("Invalid Lucas certificate");
    used.set(key, cert);
    return "prime";
  }
  // Fresh small factors can be certified even if the corpus never contained them.
  for (let d = 2n; d * d <= p; d = d === 2n ? 3n : d + 2n) {
    if (p % d === 0n) return "composite";
    if (d >= 100001n) return "open";
  }
  used.set(key, "exhaustive trial division");
  return "prime";
}

export function assessInteger(n: bigint, value: IntegerValue) {
  if (n < 1n) throw RangeError("Expected a positive natural number");
  let product = 1n;
  const seen = new Set<string>(),
    used = new Map<string, unknown>(),
    open: string[] = [];
  const wrong = (reason: string) => ({
    status: "refuted" as const,
    reason,
    artifact: { input: String(n), value },
  });
  for (const [key, e] of value.factors) {
    if (
      !/^[1-9][0-9]*$/.test(key) ||
      BigInt(key) < 2n ||
      !Number.isSafeInteger(e) ||
      e < 1 ||
      seen.has(key)
    )
      return wrong(
        "Expected distinct integer bases at least two and positive multiplicities",
      );
    seen.add(key);
    const p = BigInt(key);
    if (e > n.toString(2).length || p > n)
      return wrong("A prime power exceeds the input");
    product *= p ** BigInt(e);
    if (product > n) return wrong("The candidate product exceeds the input");
    const prime = primeEvidence(p, used);
    if (prime === "composite")
      return wrong("A proposed prime has a proper divisor");
    if (prime === "open") open.push("primality." + key);
  }
  for (const u of value.unresolved) {
    if (!/^[1-9][0-9]*$/.test(u) || BigInt(u) < 2n)
      return wrong("Invalid unresolved cofactor");
    product *= BigInt(u);
    open.push("factor." + u);
  }
  if (product !== n) return wrong("The exact product differs from the input");
  if (open.length)
    return {
      status: "unchecked" as const,
      reason: "Factorization has open obligations",
      open: [...new Set(open)],
    };
  return {
    status: "proven" as const,
    reason: "Exact product and primality of every distinct factor verified",
    artifact: { primality: Object.fromEntries(used) },
  };
}

export async function integerProposal(n: bigint) {
  const result = await factorNatural(n);
  return {
    value: {
      factors: result.factors.map(
        ({ p, exponent }): PrimePower => [String(p), exponent],
      ),
      unresolved: result.unresolved.map(String),
    },
    raw: JSON.parse(
      JSON.stringify(result, (_, v) => (typeof v === "bigint" ? String(v) : v)),
    ),
  };
}
