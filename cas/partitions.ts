import { makeTrace, type Receipt, type Verdict } from "./trace.ts";
function order(n: number) {
  if (!Number.isSafeInteger(n) || n < 0 || n > 2048)
    throw RangeError("Expected a nonnegative partition index up to 2048");
}
// Euler's generalized pentagonal recurrence, keeping every integer exact.
export function partitionCount(n: number): bigint {
  order(n);
  const p = [1n];
  for (let i = 1; i <= n; i++) {
    let sum = 0n;
    for (let k = 1; ; k++) {
      const first = (k * (3 * k - 1)) / 2,
        second = first + k;
      if (first > i) break;
      const pair = p[i - first] + (second <= i ? p[i - second] : 0n);
      sum += k % 2 ? pair : -pair;
    }
    p.push(sum);
  }
  return p[n];
}
export async function checkPartitionCount(
  n: number,
  value: string,
  receipt: Receipt,
  raw: unknown = value,
) {
  order(n);
  if (!/^-?(0|[1-9]\d*)$/.test(value))
    throw RangeError("Expected an exact decimal integer");
  // After part k, ways[j] counts partitions of j with largest part at most k.
  // Increasing j permits additional copies of k without permuting parts.
  const ways = Array<bigint>(n + 1).fill(0n);
  ways[0] = 1n;
  for (let k = 1; k <= n; k++)
    for (let j = k; j <= n; j++) ways[j] += ways[j - k];
  const exact = String(ways[n]);
  const artifact = {
    coefficientDegree: n,
    generatingProduct: "product of (1-z^k)^(-1) for k=1..n modulo z^(n+1)",
    coefficient: exact,
  };
  const verdict: Verdict =
    BigInt(value) === ways[n]
      ? {
          status: "proven",
          reason:
            "The coefficient of the finite generating product counts each unordered partition exactly once.",
          artifact,
        }
      : {
          status: "refuted",
          point: {},
          reason:
            "The exact generating-function coefficient differs from the submitted count.",
          artifact,
        };
  return {
    value,
    trace: await makeTrace(
      {
        latex: "p(" + n + ")",
        source: {
          syntax: "MathJSON",
          text: JSON.stringify(["PartitionsP", n]),
        },
      },
      { latex: value, source: { syntax: "integer", text: value } },
      raw,
      receipt,
      "partition_count",
      "defined_and_equal",
      verdict,
      "coefficient extraction in the truncated generating product",
    ),
  };
}
export async function partitions(n: number) {
  const value = String(partitionCount(n));
  return checkPartitionCount(n, value, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    command: "partitions(" + n + ")",
    representation: "exact integers",
  });
}
