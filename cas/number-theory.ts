import {
  assessInteger,
  integerProposal,
  type IntegerValue,
} from "./integer.ts";
import {
  gcd,
  inverse,
  mod,
  nthRoot,
  power,
} from "../prototypes/integer-factorization/dist/math.js";
import { translate } from "./normalize-mathjson.mjs";
import type { Verdict } from "./trace.ts";
const node = (f: unknown, h: string, n: number): f is [string, ...unknown[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function integer(f: unknown): bigint | undefined {
  if (typeof f === "number" && Number.isSafeInteger(f)) return BigInt(f);
  if (
    f &&
    typeof f === "object" &&
    !Array.isArray(f) &&
    Object.keys(f).length === 1 &&
    "num" in f &&
    typeof f.num === "string" &&
    /^-?[0-9]{1,2048}$/.test(f.num)
  )
    return BigInt(f.num);
  if (node(f, "Negate", 1)) {
    const n = integer(f[1]);
    return n === undefined ? undefined : -n;
  }
  if (!Array.isArray(f) || f.length !== 3) return;
  const a = integer(f[1]),
    b = integer(f[2]);
  if (a === undefined || b === undefined) return;
  if (f[0] === "Power") {
    if (
      b < 0n ||
      b > 8192n ||
      (a === 0n && b === 0n) ||
      BigInt((a < 0n ? -a : a).toString(2).length - 1) * b > 8192n
    )
      return;
  }
  const n =
    f[0] === "Add"
      ? a + b
      : f[0] === "Subtract"
        ? a - b
        : f[0] === "Multiply"
          ? a * b
          : f[0] === "Power"
            ? a ** b
            : undefined;
  if (n !== undefined && (n < 0n ? -n : n).toString(2).length <= 8192) return n;
}
const encode = (n: bigint) =>
  Number.isSafeInteger(Number(n)) ? Number(n) : { num: String(n) };
const open = (name: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted number-theory result leaves an exact arithmetic obligation open.",
  open: [name],
});
function factorization(n: bigint) {
  if (n < 1n || n.toString(2).length > 256) return;
  function decodeNative(raw: {
    factors: { p: string; exponent: number }[];
    unresolved: string[];
  }) {
    if (!Array.isArray(raw?.factors) || !Array.isArray(raw.unresolved))
      throw TypeError("Invalid native factorization archive");
    if (raw.unresolved.length) return ["FactorInteger", encode(n)];
    return [
      "List",
      ...raw.factors.map(({ p, exponent }) => {
        if (
          typeof p !== "string" ||
          !/^[1-9][0-9]*$/.test(p) ||
          p.length > 78 ||
          !Number.isSafeInteger(exponent) ||
          exponent < 1
        )
          throw TypeError("Invalid archived prime-power pair");
        return ["Tuple", encode(BigInt(p)), exponent];
      }),
    ];
  }
  return {
    decodeNative,
    async propose() {
      const { raw } = await integerProposal(n);
      return { value: decodeNative(raw), raw };
    },
    assess(raw: unknown): Verdict {
      if (!Array.isArray(raw) || raw[0] !== "List")
        return open("prime_power_list");
      const value: IntegerValue = { factors: [], unresolved: [] };
      for (const t of raw.slice(1)) {
        if (!node(t, "Tuple", 2) && !node(t, "List", 2))
          return open("prime_power_pair");
        const p = integer(t[1]),
          e = integer(t[2]);
        if (
          p === undefined ||
          e === undefined ||
          e < 1n ||
          e > BigInt(n.toString(2).length)
        )
          return open("exact_prime_power");
        value.factors.push([String(p), Number(e)]);
      }
      const verdict = assessInteger(n, value);
      return verdict.status === "refuted" ? { ...verdict, point: {} } : verdict;
    },
  };
}
function mersenne(n: bigint) {
  if (n < 3n || ((n + 1n) & n) !== 0n) return;
  const p = n.toString(2).length;
  let divisor = 0;
  for (let d = 2; d * d <= p; d++)
    if (p % d === 0) {
      divisor = d;
      break;
    }
  let residue = 4n;
  if (!divisor)
    for (let k = 0; k < p - 2; k++) residue = mod(residue * residue - 2n, n);
  const prime = p === 2 || (!divisor && residue === 0n);
  return {
    value: prime ? "True" : "False",
    assess(raw: unknown): Verdict {
      if (raw !== (prime ? "True" : "False") && raw !== prime)
        return open("mersenne_primality");
      return {
        status: "proven",
        reason: divisor
          ? "A proper divisor d of the exponent gives the proper factor 2^d−1."
          : p === 2
            ? "The prime exponent two yields 3, which is prime."
            : "Trial division proves the exponent prime. The exact Lucas–Lehmer recurrence starting at four determines primality by its residue after p−2 squarings.",
        artifact: {
          exponent: p,
          ...(divisor
            ? { factor: String(2n ** BigInt(divisor) - 1n) }
            : { iterations: p - 2, residue: String(residue) }),
        },
      };
    },
  };
}
function discreteLog(eq: unknown, x: unknown) {
  if (
    typeof x !== "string" ||
    !node(eq, "Equal", 2) ||
    !node(eq[1], "PowerMod", 3) ||
    eq[1][2] !== x
  )
    return;
  const a = integer(eq[1][1]),
    m = integer(eq[1][3]),
    target = integer(eq[2]);
  if (
    a === undefined ||
    m === undefined ||
    target === undefined ||
    m < 2n ||
    m > 10000000000n ||
    target < 0n ||
    target >= m ||
    gcd(a, m) !== 1n
  )
    return;
  const width = nthRoot(m, 2) + 1n;
  function propose() {
    const babies = new Map<bigint, bigint>();
    let v = 1n;
    for (let j = 0n; j < width; j++) {
      if (!babies.has(v)) babies.set(v, j);
      v = mod(v * a!, m!);
    }
    const stride = inverse(v, m!);
    let giant = target!;
    for (let i = 0n; i < width; i++) {
      const j = babies.get(giant);
      if (j !== undefined) return encode(i * width + j);
      giant = mod(giant * stride, m!);
    }
  }
  const value = propose();
  if (value === undefined) return;
  return {
    value,
    domains: { [x]: "integer" },
    relation: "integer_witness",
    assess(raw: unknown): Verdict {
      const k = integer(raw);
      if (k === undefined) return open("integer_exponent");
      const v = k < 0n ? power(inverse(a!, m!), -k, m!) : power(a!, k, m!);
      if (v !== target) return open("modular_exponentiation");
      return {
        status: "proven",
        reason:
          "Exact modular exponentiation of the submitted integer exponent produces the target residue.",
        artifact: {
          base: String(a),
          exponent: String(k),
          modulus: String(m),
          residue: String(v),
        },
      };
    },
  };
}
export function numberTheory(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "requiredForm"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const f = translate(source.command);
  if (
    node(f, "Solve", 2) &&
    typeof f[2] === "string" &&
    /^[a-z][a-z0-9]*$/.test(f[2]) &&
    source.requiredForm === "an integer witness" &&
    JSON.stringify(source.domains) === JSON.stringify({ [f[2]]: "integer" })
  )
    return discreteLog(f[1], f[2]);
  if (
    source.requiredForm !== undefined ||
    (source.domains !== undefined && JSON.stringify(source.domains) !== "{}")
  )
    return;
  if (node(f, "FactorInteger", 1) || node(f, "IsPrime", 1)) {
    const n = integer(f[1]);
    if (n !== undefined)
      return f[0] === "IsPrime" ? mersenne(n) : factorization(n);
  }
}
