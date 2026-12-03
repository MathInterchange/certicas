import {
  plus,
  times,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
type Sym = { kind: "OMS"; cd: string; name: string };
type Var = { kind: "OMV"; name: string };
export type Term =
  | Var
  | Sym
  | { kind: "OMI"; integer: number }
  | { kind: "OMA"; applicant: Term; arguments: Term[] }
  | { kind: "OMBIND"; binder: Sym; variables: Var[]; object: Term };
type Rule = {
  id: string;
  pattern: Term;
  replacement: Term;
  conditions: Term[];
  independent?: { variable: string; of: string }[];
  verification: { domain: string; certified: boolean; status: string }[];
};
type Catalog = {
  ruleset: string;
  profiles: Record<string, { rules: string[] }>;
  rules: Rule[];
};
type Env = Map<string, Term>;
const symbol = (s: Term) =>
  s.kind === "OMS" ? s.cd + "#" + s.name : undefined;
function same(a: Term, b: Term): boolean {
  if (a.kind === "OMV") return b.kind === "OMV" && a.name === b.name;
  if (a.kind === "OMI") return b.kind === "OMI" && a.integer === b.integer;
  if (a.kind === "OMS") return b.kind === "OMS" && symbol(a) === symbol(b);
  if (a.kind === "OMA")
    return (
      b.kind === "OMA" &&
      same(a.applicant, b.applicant) &&
      a.arguments.length === b.arguments.length &&
      a.arguments.every((t, i) => same(t, b.arguments[i]))
    );
  return (
    b.kind === "OMBIND" &&
    same(a.binder, b.binder) &&
    a.variables.length === b.variables.length &&
    a.variables.every((v, i) => same(v, b.variables[i])) &&
    same(a.object, b.object)
  );
}
function match(p: Term, t: Term, env: Env): boolean {
  if (p.kind === "OMV") {
    const bound = env.get(p.name);
    if (bound) return same(bound, t);
    env.set(p.name, t);
    return true;
  }
  if (p.kind === "OMA")
    return (
      t.kind === "OMA" &&
      same(p.applicant, t.applicant) &&
      p.arguments.length === t.arguments.length &&
      p.arguments.every((a, i) => match(a, t.arguments[i], env))
    );
  if (p.kind === "OMBIND")
    return (
      t.kind === "OMBIND" &&
      same(p.binder, t.binder) &&
      p.variables.length === t.variables.length &&
      p.variables.every((v, i) => match(v, t.variables[i], env)) &&
      match(p.object, t.object, env)
    );
  return same(p, t);
}
function subst(p: Term, env: Env): Term {
  if (p.kind === "OMV") return env.get(p.name) ?? p;
  if (p.kind === "OMA")
    return { ...p, arguments: p.arguments.map((a) => subst(a, env)) };
  if (p.kind === "OMBIND")
    return {
      ...p,
      variables: p.variables.map((v) => {
        const b = env.get(v.name);
        return b?.kind === "OMV" ? b : v;
      }),
      object: subst(p.object, env),
    };
  return p;
}
function free(p: Term, name: string): boolean {
  if (p.kind === "OMV") return p.name === name;
  if (p.kind === "OMA")
    return free(p.applicant, name) || p.arguments.some((a) => free(a, name));
  return (
    p.kind === "OMBIND" &&
    !p.variables.some((v) => v.name === name) &&
    free(p.object, name)
  );
}
function number(p: Term): Rational | undefined {
  if (p.kind === "OMI" && Number.isSafeInteger(p.integer))
    return [BigInt(p.integer), 1n];
  if (
    p.kind !== "OMA" ||
    p.applicant.kind !== "OMS" ||
    p.applicant.cd !== "arith1"
  )
    return;
  const [a, b] = p.arguments.map(number);
  if (!a) return;
  if (p.applicant.name === "unary_minus") return [-a[0], a[1]];
  if (!b) return;
  switch (p.applicant.name) {
    case "plus":
      return plus(a, b);
    case "minus":
      return plus(a, [-b[0], b[1]]);
    case "times":
      return times(a, b);
    case "divide":
      return b[0] ? times(a, rational(b[1], b[0])) : undefined;
    case "power": {
      if (b[1] !== 1n || b[0] < -128n || b[0] > 128n || (!a[0] && b[0] < 0n))
        return;
      const e = b[0] < 0n ? -b[0] : b[0];
      const n = a[0] ** e,
        d = a[1] ** e;
      return b[0] < 0n ? rational(d, n) : rational(n, d);
    }
  }
}
function guard(p: Term): boolean | undefined {
  if (p.kind !== "OMA") return;
  const [a, b] = p.arguments,
    op = symbol(p.applicant);
  if (op === "logic1#or" || op === "logic1#and") {
    const l = guard(a),
      r = guard(b);
    return op === "logic1#or"
      ? l === true || r === true
        ? true
        : l === false && r === false
          ? false
          : undefined
      : l === false || r === false
        ? false
        : l === true && r === true
          ? true
          : undefined;
  }
  const x = number(a);
  if (!x) return;
  if (op === "set1#in")
    return b.kind === "OMS" && symbol(b) === "setname1#Z"
      ? x[1] === 1n
      : undefined;
  const y = number(b);
  if (!y) return;
  const d = x[0] * y[1] - y[0] * x[1];
  switch (op) {
    case "relation1#eq":
      return d === 0n;
    case "relation1#neq":
      return d !== 0n;
    case "relation1#gt":
      return d > 0n;
    case "relation1#lt":
      return d < 0n;
    case "relation1#geq":
      return d >= 0n;
    case "relation1#leq":
      return d <= 0n;
  }
}
function recursive(p: Term): boolean {
  if (p.kind === "OMBIND") return recursive(p.object);
  return (
    p.kind === "OMA" &&
    (symbol(p.applicant) === "calculus1#int" ||
      recursive(p.applicant) ||
      p.arguments.some(recursive))
  );
}
export function compileProfile(
  catalog: Catalog,
  profile: string,
  domain: string,
) {
  const calculus = ["calculus", "integration"].includes(catalog.ruleset);
  const byId = new Map(catalog.rules.map((r) => [r.id, r]));
  const rules = catalog.profiles[profile].rules
    .map((id) => {
      const r = byId.get(id);
      if (!r) throw Error("Missing rule " + id);
      return r;
    })
    .filter(
      (r) =>
        r.verification.some(
          (v) => v.domain === domain && v.certified && v.status === "proved",
        ) && (calculus ? !recursive(r.replacement) : !r.conditions.length),
    );
  type Hit = { id: string; result: Term };
  function step(input: Term): Hit | undefined {
    for (const r of rules) {
      const env: Env = new Map();
      if (!match(r.pattern, input, env)) continue;
      if (
        r.independent &&
        !r.independent.every(({ of, variable }) => {
          const t = env.get(variable),
            v = env.get(of);
          return t && v?.kind === "OMV" && !free(t, v.name);
        })
      )
        continue;
      if (!r.conditions.every((c) => guard(subst(c, env)) === true)) continue;
      return { id: r.id, result: subst(r.replacement, env) };
    }
    if (calculus) return;
    if (input.kind === "OMA")
      for (const [i, t] of input.arguments.entries()) {
        const hit = step(t);
        if (hit) {
          const args = [...input.arguments];
          args[i] = hit.result;
          return { id: hit.id, result: { ...input, arguments: args } };
        }
      }
    if (input.kind === "OMBIND") {
      const hit = step(input.object);
      if (hit) return { id: hit.id, result: { ...input, object: hit.result } };
    }
  }
  return (input: Term, fuel: number) => {
    if (!Number.isSafeInteger(fuel) || fuel < 0)
      throw RangeError("Invalid step budget");
    let result = input;
    const trace: string[] = [];
    while (trace.length < fuel) {
      const hit = step(result);
      if (!hit) return { result, trace, normal: true };
      trace.push(hit.id);
      result = hit.result;
    }
    return { result, trace, normal: !step(result) };
  };
}
