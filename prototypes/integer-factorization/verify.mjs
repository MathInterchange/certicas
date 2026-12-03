// Independent recursive Lucas certificate and exact product verification.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
const read = (p) => JSON.parse(readFileSync(new URL(p, import.meta.url)));
const certificates = read("./certificates.json"),
  verified = new Set();
function gcd(a, b) {
  while (b) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}
function pow(a, e, p) {
  let b = 1n;
  while (e) {
    if (e % 2n) b = (b * a) % p;
    e /= 2n;
    a = (a * a) % p;
  }
  return b;
}
function prime(p) {
  if (verified.has(p)) return;
  assert(
    p >= 2n && Object.hasOwn(certificates, String(p)),
    "Missing prime certificate " + p,
  );
  if (p > 2n) {
    const { a, p_minus_one } = certificates[String(p)],
      w = BigInt(a);
    assert(w > 1n && w < p);
    let product = 1n;
    for (const [key, e] of Object.entries(p_minus_one)) {
      const q = BigInt(key);
      assert(q < p && q >= 2n && Number.isSafeInteger(e) && e > 0);
      prime(q);
      product *= q ** BigInt(e);
      assert.equal(gcd(pow(w, (p - 1n) / q, p) - 1n, p), 1n);
    }
    assert.equal(product, p - 1n);
    assert.equal(pow(w, p - 1n, p), 1n);
  }
  verified.add(p);
}
export function verifyFactors(n, parts) {
  let product = 1n;
  for (const [p, e] of parts) {
    assert(Number.isSafeInteger(e) && e > 0);
    prime(p);
    product *= p ** BigInt(e);
  }
  assert.equal(product, n);
}
