import { SparseRing, nonzeroPoint } from "./sparse.ts";
import { expand, polynomialFormula } from "./polynomial-primitive.ts";
import { translate } from "./normalize-mathjson.mjs";

function validExpression(f, names) {
  if (typeof f === "number") return Number.isSafeInteger(f);
  if (typeof f === "string") return names.includes(f);
  if (!Array.isArray(f)) return false;
  const [h, ...args] = f;
  const bounds = {
    Add: [2, Infinity],
    Multiply: [2, Infinity],
    Negate: [1, 1],
    Power: [2, 2],
    Divide: [2, 2],
    Rational: [2, 2],
    Subtract: [2, 2],
    Square: [1, 1],
    Sin: [1, 1],
    Cos: [1, 1],
    Sinh: [1, 1],
    Cosh: [1, 1],
    Tan: [1, 1],
    Exp: [1, 1],
    Ln: [1, 1],
  };
  if (typeof h !== "string" || !Object.hasOwn(bounds, h)) return false;
  const [minimum, maximum] = bounds[h];
  if (args.length < minimum || args.length > maximum) return false;
  return args.every((a) => validExpression(a, names));
}
function restoreFunctions(f) {
  if (Array.isArray(f)) return [f[0], ...f.slice(1).map(restoreFunctions)];
  const m = typeof f === "string" && /^(Sin|Cos|Sinh|Cosh)_(.+)$/.exec(f);
  return m ? [m[1], m[2]] : f;
}
const namesIn = (f) =>
  typeof f === "string"
    ? [f]
    : Array.isArray(f)
      ? f.slice(1).flatMap(namesIn)
      : [];
// Exact equality on the domain of the input. A denominator cancelled in a
// proposal still belongs to the original domain. A new denominator is allowed
// only if its nonvanishing follows from an input guard by exact divisibility.
function fieldForm(ring, node, names) {
  const one = ring.constant(1),
    nonzero = [],
    positive = [],
    identities = new Set();
  const leaf = (n) => ({ n, d: one });
  const divide = (l, r) => {
    if (!r.n.terms.length) return;
    nonzero.push(r.n);
    return { n: l.n.mul(r.d), d: l.d.mul(r.n) };
  };
  const symbol = (f, v) =>
    Array.isArray(f) && f.length === 2 && f[0] === v && names.includes(f[1]);
  function read(f) {
    const p = expand(ring, f);
    if (p) return leaf(p);
    if (!Array.isArray(f)) return;
    const [h, l, r] = f;
    if (h === "Exp" && f.length === 2 && symbol(l, "Ln")) {
      positive.push(l[1]);
      identities.add(`exp(log(${l[1]}))=${l[1]} for ${l[1]}>0`);
      return leaf(ring.generator(l[1]));
    }
    if (h === "Power" && r === 2 && (symbol(l, "Cos") || symbol(l, "Cosh"))) {
      const hyperbolic = l[0] === "Cosh",
        s = ring.generator((hyperbolic ? "Sinh_" : "Sin_") + l[1]).pow(2);
      identities.add(
        hyperbolic
          ? `cosh(${l[1]})^2=1+sinh(${l[1]})^2`
          : `cos(${l[1]})^2=1-sin(${l[1]})^2`,
      );
      return leaf(hyperbolic ? one.add(s) : one.sub(s));
    }
    if (["Sin", "Cos", "Sinh", "Cosh", "Tan"].some((h) => symbol(f, h))) {
      if (h !== "Tan") return leaf(ring.generator(h + "_" + l));
      identities.add(
        `tan(${l})=sin(${l})/cos(${l}) where cos(${l}) is nonzero`,
      );
      return divide(
        leaf(ring.generator("Sin_" + l)),
        leaf(ring.generator("Cos_" + l)),
      );
    }
    if (h === "Negate" && f.length === 2) {
      const u = read(l);
      if (u) return { n: u.n.scale([-1n, 1n]), d: u.d };
      return;
    }
    if (f.length !== 3) return;
    const u = read(l);
    if (!u) return;
    if (h === "Power") {
      if (!Number.isSafeInteger(r) || r <= 0 || r > 64) return;
      return { n: u.n.pow(r), d: u.d.pow(r) };
    }
    const v = read(r);
    if (!v) return;
    if (h === "Divide") return divide(u, v);
    if (h === "Multiply") return { n: u.n.mul(v.n), d: u.d.mul(v.d) };
    if (h === "Add" || h === "Subtract") {
      const m = u.n.mul(v.d),
        n = v.n.mul(u.d);
      return { n: h === "Add" ? m.add(n) : m.sub(n), d: u.d.mul(v.d) };
    }
  }
  // Symbols standing for transcendental values are allocated internally.
  if (!validExpression(node, names)) return;
  const pair = read(translate(node));
  if (pair) return { ...pair, nonzero, positive, identities: [...identities] };
}
const open = (reason) => ({
  status: "unchecked",
  reason,
  open: ["verify_definedness_and_identity"],
});
function terms(f) {
  return Array.isArray(f) && f[0] === "Add" ? f.slice(1).flatMap(terms) : [f];
}
function monomial(f, names) {
  if (typeof f === "number") return Number.isSafeInteger(f);
  if (typeof f === "string") return names.includes(f);
  if (!Array.isArray(f)) return false;
  const [h, ...args] = f;
  if (h === "Negate") return args.length === 1 && monomial(args[0], names);
  if (h === "Multiply")
    return args.length >= 2 && args.every((a) => monomial(a, names));
  return (
    h === "Power" &&
    args.length === 2 &&
    names.includes(args[0]) &&
    Number.isSafeInteger(args[1]) &&
    args[1] > 0
  );
}
function propose(source) {
  const { command, domains } = source;
  if (
    !Array.isArray(command) ||
    command.length !== 2 ||
    !["Expand", "Simplify"].includes(command[0]) ||
    !domains ||
    typeof domains !== "object" ||
    Array.isArray(domains) ||
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "relation"].includes(k),
    ) ||
    Object.values(domains).some((t) => t !== "real") ||
    (source.premises !== undefined &&
      (!Array.isArray(source.premises) || source.premises.length !== 0)) ||
    (source.relation !== undefined && source.relation !== "defined_and_equal")
  )
    return;
  const [op, f] = command,
    names = Object.keys(domains);
  if (!names.length || !names.every((v) => /^[a-z][a-z0-9_]*$/.test(v))) return;
  const ring = new SparseRing(
    [
      ...names,
      ...names.flatMap((v) =>
        ["Sin", "Cos", "Sinh", "Cosh"].map((h) => h + "_" + v),
      ),
    ],
    "grevlex",
  );
  const sourceForm = fieldForm(ring, f, names);
  if (!sourceForm) return;
  const p = sourceForm.n.quotient(sourceForm.d);
  if (!p) return;
  const value = polynomialFormula(p);
  if (value === undefined || namesIn(value).some((v) => !names.includes(v)))
    return;
  function assess(candidate) {
    const out = fieldForm(ring, candidate, names);
    if (!out)
      return open(
        "The submitted expression is outside the exact polynomial and identity checker.",
      );
    const guards = sourceForm.nonzero.reduce(
      (product, g) => product.mul(g),
      ring.constant(1),
    );
    if (
      out.positive.some((v) => !sourceForm.positive.includes(v)) ||
      out.nonzero.some((g) => !guards.quotient(g))
    )
      return open(
        "The output may introduce a pole or a logarithm outside the input's definedness conditions.",
      );
    const residual = sourceForm.n.mul(out.d).sub(out.n.mul(sourceForm.d));
    if (residual.terms.length) {
      // Formal trig variables cannot be used as arbitrary coordinates for a
      // refutation. For plain polynomials choose a witness off every pole.
      if (
        [...sourceForm.nonzero, ...out.nonzero, residual].some((q) =>
          q.terms.some(([v]) => v.slice(names.length).some(Boolean)),
        )
      )
        return open(
          "The expressions differ formally. A real counterexample or another identity is required.",
        );
      // nonzeroPoint picks nonnegative integers. Multiplying by each
      // positive coordinate forces the selected integer to be strictly positive.
      const witness = nonzeroPoint(
        sourceForm.positive.reduce(
          (w, v) => w.mul(ring.generator(v)),
          residual.mul(guards),
        ),
      );
      return {
        status: "refuted",
        reason:
          "The exact residual is nonzero at a rational point in the input domain.",
        point: Object.fromEntries(names.map((v) => [v, witness[v]])),
      };
    }
    if (op === "Expand") {
      const normalized = translate(candidate),
        summands = terms(normalized);
      if (
        summands.length !== Math.max(1, p.terms.length) ||
        !summands.every((t) => monomial(t, names))
      )
        return {
          status: "unchecked",
          reason:
            "Equality holds but the candidate is not a collected sum of monomials.",
          open: ["expanded_normal_form"],
        };
    }
    return {
      status: "proven",
      reason:
        op === "Expand"
          ? "Exact coefficient equality and the collected monomial form establish the expansion."
          : "Exact cross multiplication and the recorded identities establish equality wherever the original real expression is defined.",
      artifact: {
        ring: "QQ",
        variables: names,
        checkedIdentity:
          "input numerator * output denominator = output numerator * input denominator",
        identities: [...new Set([...sourceForm.identities, ...out.identities])],
        nonzero: sourceForm.nonzero
          .map((g) => restoreFunctions(polynomialFormula(g)))
          .filter(
            (v, i, all) =>
              all.findIndex((w) => JSON.stringify(w) === JSON.stringify(v)) ===
              i,
          ),
        positive: sourceForm.positive,
        ...(op === "Expand" ? { monomials: p.terms.length } : {}),
      },
    };
  }
  return {
    value,
    assess(candidate) {
      try {
        return assess(candidate);
      } catch (error) {
        if (!(error instanceof RangeError)) throw error;
        return open("The candidate exceeds the exact algebra budget.");
      }
    },
  };
}

/** Propose a real-domain MathJSON Expand or Simplify result and check candidates on the source domain. */
export function realAlgebra(source) {
  if (!source || typeof source !== "object" || Array.isArray(source)) return;
  try {
    return propose(source);
  } catch (error) {
    if (!(error instanceof RangeError)) throw error;
  }
}
