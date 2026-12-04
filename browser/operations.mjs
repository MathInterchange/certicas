// Route a public `compute` request to the checked methods of the kernel
// dispatcher. A method is accepted only when it binds the requested relation
// and its own variable domains agree with the declared ones. Some methods
// check their claim on C: Taylor jets of entire functions, partial fractions
// and Groebner bases are rational or polynomial identities, which then also
// hold on R. For those commands a declared real variable may be widened to the
// complex plane, and the trace records the wider domain that was checked.
import { checkedRequest } from "../cas/checked-request.mjs";
import { publicCommands } from "./public-operations.mjs";

const kinds = { R: "real", Z: "integer", C: "complex" };
const widening = {
  Series: { real: ["complex"] },
  PartialFraction: { real: ["complex"] },
  GroebnerBasis: { real: ["complex"] },
};
const transforms = [
  "LaplaceTransform",
  "InverseLaplaceTransform",
  "ZTransform",
  "InverseZTransform",
];

function symbols(f, out = new Set()) {
  if (typeof f === "string") out.add(f);
  else if (Array.isArray(f)) for (const a of f.slice(1)) symbols(a, out);
  return out;
}

export function dispatch(input, domains, premises, relation) {
  const declared = Object.fromEntries(
    Object.entries(domains).map(([v, d]) => [v, kinds[d]]),
  );
  if (!Object.hasOwn(publicCommands, input[0])) return;
  const accepted = publicCommands[input[0]];
  const used = symbols(input);
  const mentioned = Object.fromEntries(
    Object.entries(declared).filter(([v]) => used.has(v)),
  );
  if (Object.values(mentioned).some((kind) => !accepted.includes(kind))) return;
  const integers = Object.fromEntries(
    Object.entries(mentioned).filter(([, d]) => d === "integer"),
  );
  const extra = {
    ...(premises.length ? { premises } : {}),
    ...(transforms.includes(input[0]) ? { convention: "unilateral" } : {}),
  };
  const shapes = [declared, mentioned, integers, undefined];
  const tried = new Set();
  for (const d of shapes) {
    const key = JSON.stringify(d ?? null);
    if (tried.has(key)) continue;
    tried.add(key);
    const source = {
      command: input,
      ...(d && Object.keys(d).length ? { domains: d } : {}),
      ...extra,
    };
    let study;
    try {
      study = checkedRequest({ ...source, relation });
    } catch {
      study = undefined;
    }
    if (!study) continue;
    const own = study.domains ?? {};
    const conflict = Object.entries(mentioned).some(([v, kind]) =>
      Object.hasOwn(own, v)
        ? own[v] !== kind &&
          !widening[input[0]]?.[kind]?.includes(own[v])
        : kind === "integer",
    );
    if (conflict) continue;
    return study;
  }
}
