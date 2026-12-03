import { claimBinding } from "../cas/trace.ts";
// The final producer creates its claim first. Rebind it to the full attempted route.
export async function withRoute(
  trace,
  attempts,
  intermediate,
  selected = attempts.length - 1,
) {
  if (attempts.length < 2) return trace;
  const result = structuredClone(trace);
  if (
    !Number.isInteger(selected) ||
    selected < 0 ||
    selected >= attempts.length
  )
    throw Error("Invalid selected attempt");
  const [producer] = result.context.received;
  result.context.received = attempts.map((a, i) =>
    i === selected
      ? producer
      : {
          ...a,
          id: "attempt-" + (i + 1),
          premises: a.premises ?? [],
          native: intermediate[i]
            ? [
                ...(a.native ?? []),
                { syntax: "json", text: JSON.stringify(intermediate[i]) },
              ]
            : (a.native ?? []),
        },
  );
  for (const step of result.steps)
    if (step.assessment.status !== "unchecked")
      step.assessment.evidence.binding = await claimBinding(
        result.context,
        step.receipt,
        step.proposal,
      );
  return result;
}
