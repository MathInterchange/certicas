// Measure rational reconstruction on a second modular image of a Katsura system.
import { readFileSync, writeFileSync } from "node:fs";
import { strict as assert } from "node:assert";
import { parseIdealPolynomial } from "../cas/groebner.ts";
import { gcd } from "../prototypes/integer-factorization/math.ts";
import { guidedBasis } from "../cas/graded-basis.ts";

const index = process.argv.includes("G9") ? 9 : 7;
const share = process.argv.includes("--row-denominator");
const cases = new Map();
for (const line of readFileSync(
  new URL("./results/comparison.jsonl", import.meta.url),
  "utf8",
)
  .trimEnd()
  .split("\n")) {
  if (!line.includes('"family":"G"')) continue;
  const r = JSON.parse(line);
  if (r.mode === "kernel" && [index, index + 1].includes(r.index))
    cases.set(r.index, r);
}
const source = cases.get(index).input,
  pilot = cases.get(index + 1),
  fresh = BigInt(pilot.input.characteristic);
assert.deepEqual({ ...source, characteristic: Number(fresh) }, pilot.input);
// Proth prime. The largest modular multiply-add has at most 2,010 bits.
const p = (13n << 1000n) + 1n;
let base = 3n,
  power = p / 2n,
  value = 1n;
while (power) {
  if (power & 1n) value = (value * base) % p;
  base = (base * base) % p;
  power /= 2n;
}
assert.equal(value, p - 1n);
const cap = 24_000_000,
  top = {},
  lift = {},
  start = performance.now();
const polys = source.polynomials.map((s) => parseIdealPolynomial(source, s));
const { basis, witness } = guidedBasis(polys, p, cap, top, lift);
if (!pilot.value)
  throw Error("Run the prime-field case before the rational lift");
const check = pilot.value.basis.map((s) =>
  parseIdealPolynomial(pilot.input, s),
);
assert.equal(check.length, basis.length);
let operations = (top.operations ?? 0) + (lift.operations ?? 0),
  matched = 0,
  ambiguous = 0,
  disagreed = 0;
function reconstruct(v) {
  let a = p,
    b = v,
    c = 0n,
    d = 1n;
  while (2n * b * b > p) {
    if (++operations > cap)
      throw RangeError("reconstruction term budget exhausted");
    const q = a / b;
    [a, b] = [b, a - q * b];
    [c, d] = [d, c - q * d];
  }
  return !d || 2n * d * d > p ? undefined : [b, d];
}
const result = {
  case: "G" + index,
  sharedDenominators: share,
  method:
    "1004-bit Proth image and balanced rational reconstruction filtered at the benchmark prime",
  prime: p.toString(),
  bits: 1004,
  heightBits: 502,
  termBudget: cap,
  guideOperations: top.operations,
  liftOperations: lift.operations,
  rows: basis.length,
};
const emit = process.argv.indexOf("--candidate");
const terms = [];
let maxHeight = 0;
try {
  for (const [i, row] of basis.entries()) {
    const decoded = [];
    let denominator = 1n;
    const other = new Map(check[i].terms.map(([e, [v]]) => [e.join(","), v]));
    assert.deepEqual(row.terms[0][0], check[i].terms[0][0]);
    for (const [e, [v]] of row.terms) {
      const key = e.join(","),
        expected = other.get(key) ?? 0n;
      other.delete(key);
      let q;
      if (share) {
        if (++operations > cap)
          throw RangeError("reconstruction term budget exhausted");
        let a = (v * denominator) % p;
        if (2n * a > p) a -= p;
        if (2n * a * a <= p) {
          const g = gcd(a, denominator);
          q = [a / g, denominator / g];
        }
      }
      if (!q) {
        q = reconstruct(v);
        if (share && q) {
          const d = q[1] < 0n ? -q[1] : q[1],
            combined = (denominator / gcd(denominator, d)) * d;
          denominator = 2n * combined * combined <= p ? combined : d;
        }
      }
      if (!q) ambiguous++;
      else if (q[1] % fresh === 0n || (q[0] - expected * q[1]) % fresh !== 0n)
        disagreed++;
      else {
        matched++;
        maxHeight = Math.max(
          maxHeight,
          ...q.map((v) => (v < 0n ? -v : v).toString(2).length),
        );
        if (emit >= 0) decoded.push([e, q.map(String)]);
      }
    }
    disagreed += other.size;
    if (emit >= 0) terms.push(decoded);
  }
  if (emit >= 0 && !ambiguous && !disagreed)
    writeFileSync(
      process.argv[emit + 1],
      JSON.stringify({
        case: "G" + index,
        input: polys.map((f) => f.terms.map(([e, c]) => [e, c.map(String)])),
        basis: terms,
        witness,
      }),
    );
  result.maxHeightBits = maxHeight;
  result.stage =
    ambiguous || disagreed
      ? "no full bounded rational candidate at the fresh prime"
      : "all rational candidates pass the fresh prime; exact membership required";
} catch (e) {
  if (!(e instanceof RangeError)) throw e;
  result.stop = e.message;
}
console.log(
  JSON.stringify({
    ...result,
    matched,
    ambiguous,
    disagreed,
    operations,
    elapsedMs: Math.round(performance.now() - start),
  }),
);
