import { makeTrace, type Json, type Receipt, type Verdict } from "./trace.ts";
type Sign = "gt" | "geq" | "lt" | "leq";
export type SignPremise = { id: string; sign: Sign };
const masks: Record<Sign, number> = { gt: 4, geq: 6, lt: 1, leq: 3 };
const symbols = { gt: ">", geq: "\\ge ", lt: "<", leq: "\\le " };
const mask = (premises: SignPremise[]) =>
  premises.reduce((bits, p) => bits & masks[p.sign], 7);
function validate(name: string, premises: SignPremise[]) {
  if (!/^[a-zA-Z][a-zA-Z0-9]*$/.test(name))
    throw RangeError("Expected a real variable name");
  if (
    !premises.every(
      (p) =>
        typeof p.id === "string" && p.id.length && Object.hasOwn(masks, p.sign),
    ) ||
    new Set(premises.map((p) => p.id)).size !== premises.length
  )
    throw RangeError("Invalid sign premise");
  if (!mask(premises)) throw RangeError("Inconsistent sign premises");
}
function sufficient(premises: SignPremise[], accepted: number) {
  if (accepted === 7) return [];
  const single = premises.find((p) => (masks[p.sign] & ~accepted) === 0);
  if (single) return [single.id];
  for (const [i, p] of premises.entries())
    for (const q of premises.slice(i + 1))
      if ((masks[p.sign] & masks[q.sign] & ~accepted) === 0)
        return [p.id, q.id];
  throw Error("No sufficient premises found");
}
export async function checkSqrtSquare(
  name: string,
  premises: SignPremise[],
  value: unknown,
  receipt: Receipt,
  raw: unknown = value,
) {
  validate(name, premises);
  if (receipt.premises?.some((id) => !premises.some((p) => p.id === id)))
    throw RangeError("Unknown received premise");
  const syntax = "MathJSON",
    same = (a: unknown, b: unknown) => JSON.stringify(a) === JSON.stringify(b);
  const src = (node: unknown) => ({ syntax, text: JSON.stringify(node) });
  const input = ["Sqrt", ["Power", name, 2]],
    opposite = ["Negate", name],
    absolute = ["Abs", name];
  const accepted =
    value === name
      ? 6
      : same(value, opposite)
        ? 3
        : same(value, absolute) || same(value, input)
          ? 7
          : value === 0
            ? 2
            : undefined;
  let verdict: Verdict;
  if (accepted === undefined)
    verdict = {
      status: "unchecked",
      reason: "Candidate is outside the sign checker",
      open: ["absolute_value_identity"],
    };
  else {
    const failure = mask(premises) & ~accepted;
    if (failure) {
      const at = failure & 1 ? -1 : failure & 2 ? 0 : 1;
      verdict = {
        status: "refuted",
        reason:
          "The candidate differs from the nonnegative square root at the given point",
        point: { [name]: { numerator: String(at), denominator: "1" } },
        artifact: {
          inputValue: Math.abs(at),
          proposedValue: value === 0 ? 0 : value === name ? at : -at,
        },
      };
    } else
      verdict = {
        status: "proven",
        reason:
          "The principal square root of a real square is its absolute value. The selected expression equals it in each admissible sign case.",
        used: sufficient(premises, accepted),
        artifact: { admissibleSignMask: mask(premises) },
      };
  }
  const variables: Json[] = [
    {
      name,
      membership: {
        kind: "OMA",
        applicant: { kind: "OMS", cd: "set1", name: "in" },
        arguments: [
          { kind: "OMV", name },
          { kind: "OMS", cd: "setname1", name: "R" },
        ] satisfies [Json, Json],
      },
    },
  ];
  const base = "http://www.openmath.org/cd";
  const dictionaries = [
    {
      base,
      cd: "set1",
      sha256:
        "6d4995d2e7f1f24e062f52f600f33cceabe24e3055927e668dbea6a5dd0c5ea2",
    },
    {
      base,
      cd: "setname1",
      sha256:
        "746cc460c6aec8601d72dbfe16b99451dcd24f165b2d9ec4f77b4f391bd54abd",
    },
  ];
  const heads = {
    gt: "Greater",
    geq: "GreaterEqual",
    lt: "Less",
    leq: "LessEqual",
  };
  const declared = premises.map((p) => ({
    id: p.id,
    expression: {
      latex: name + symbols[p.sign] + "0",
      source: src([heads[p.sign], name, 0]),
    },
  }));
  const latex =
    value === name
      ? name
      : same(value, opposite)
        ? "-" + name
        : same(value, absolute)
          ? "\\left|" + name + "\\right|"
          : same(value, input)
            ? "\\sqrt{" + name + "^2}"
            : value === 0
              ? "0"
              : "\\text{candidate}";
  const trace = await makeTrace(
    { latex: "\\sqrt{" + name + "^2}", source: src(input) },
    { latex, source: src(value) },
    raw,
    receipt,
    "simplify",
    "defined_and_equal",
    verdict,
    "exact real sign partition",
    variables,
    dictionaries,
    undefined,
    declared,
  );
  return { value, trace };
}
export async function simplifySqrtSquare(
  name: string,
  premises: SignPremise[] = [],
) {
  validate(name, premises);
  const bits = mask(premises),
    value =
      bits === 2
        ? 0
        : !(bits & 1)
          ? name
          : !(bits & 4)
            ? ["Negate", name]
            : ["Abs", name];
  return checkSqrtSquare(name, premises, value, {
    id: "kernel",
    engine: "checked-cas",
    version: "0.1.0",
    command: JSON.stringify({
      operation: "simplifySqrtSquare",
      name,
      premises,
    }),
    representation: "MathJSON",
    premises: premises.map((p) => p.id),
  });
}
export async function splitSqrtSquare(name: string) {
  const branches: SignPremise[][] = [
    [{ id: "negative", sign: "lt" }],
    [{ id: "nonnegative", sign: "geq" }],
  ];
  return Promise.all(branches.map((p) => simplifySqrtSquare(name, p)));
}
