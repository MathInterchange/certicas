export type Json =
  string | number | boolean | null | Json[] | { [key: string]: Json };
// Inputs here come from JSON serialization. Sorting UTF-16 keys gives RFC 8785 ordering.
function canonical(x: Json): string {
  if (x === null || typeof x !== "object") return JSON.stringify(x);
  if (Array.isArray(x)) return "[" + x.map(canonical).join(",") + "]";
  return (
    "{" +
    Object.keys(x)
      .sort()
      .map((k) => JSON.stringify(k) + ":" + canonical(x[k]))
      .join(",") +
    "}"
  );
}
export async function claimBinding(
  context: unknown,
  receipt: string,
  proposal: unknown,
) {
  const bytes = new TextEncoder().encode(
    canonical(JSON.parse(JSON.stringify({ context, receipt, proposal }))),
  );
  return Array.from(
    new Uint8Array(await crypto.subtle.digest("SHA-256", bytes)),
    (b) => b.toString(16).padStart(2, "0"),
  ).join("");
}
export type Receipt = {
  id: string;
  engine: string;
  version: string;
  command: string;
  representation: string;
  settings?: Record<string, Json>;
  premises?: string[];
  native?: { syntax: string; text: string }[];
};
export type Expression = {
  latex: string;
  source: { syntax: string; text: string };
};
export type Verdict = {
  status: "proven" | "refuted" | "unchecked";
  reason: string;
  artifact?: unknown;
  point?: Record<string, { numerator: string; denominator: string }>;
  open?: string[];
  used?: string[];
};
export async function makeTrace(
  input: Expression,
  value: Expression,
  raw: unknown,
  receipt: Receipt,
  operation: string,
  relation: string,
  verdict: Verdict,
  method: string,
  variables: Json[] = [],
  dictionaries: Json[] = [],
  variable?: string,
  premises: { id: string; expression: Expression }[] = [],
  settings: Record<string, Json> = {},
) {
  const context = {
    id: "context",
    variables,
    premises,
    settings,
    received: [{ ...receipt, premises: receipt.premises ?? [] }],
    dictionaries,
  };
  const proposal = {
    request: {
      operation,
      input,
      context: context.id,
      relation: variable ? { kind: relation, variable } : { kind: relation },
    },
    value,
    raw: { syntax: "json", text: JSON.stringify(raw) },
  };
  const id = "result",
    status = verdict.status;
  const remaining = (verdict.open ?? []).map((id) => ({
    id,
    description: { kind: "verify", params: { obligation: id } },
  }));
  const base = {
    status,
    used: verdict.used ?? [],
    remaining,
    reason: verdict.reason,
  };
  const binding = await claimBinding(context, receipt.id, proposal);
  const evidence = {
    binding,
    checker: "checked-cas/1",
    representation: "exact arithmetic",
    method,
    argument: verdict.reason,
    artifact: verdict.artifact,
  };
  const assessment =
    status === "unchecked"
      ? { ...base, detail: "unresolved" }
      : {
          ...base,
          evidence:
            status === "refuted"
              ? { ...evidence, point: verdict.point ?? {} }
              : evidence,
        };
  return {
    context,
    version: "0.1.0",
    steps: [
      {
        id,
        receipt: receipt.id,
        description: { kind: operation, params: {} },
        proposal,
        assessment,
      },
    ],
    summary: {
      status:
        status === "proven"
          ? "valid"
          : status === "refuted"
            ? "refuted"
            : "incomplete",
      used: verdict.used ?? [],
      refuted: status === "refuted" ? [id] : [],
      unchecked: status === "unchecked" ? [id] : [],
      open: remaining.map((o) => ({ step: id, obligation: o.id })),
    },
  };
}
