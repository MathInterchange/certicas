// Polynomial moments in log(x) of a logarithm with monomial argument.
// The identities d Li_s(z)/dx = Li_(s-1)(z) z'/z and Li_1(z)=-log(1-z)
// also give inverse circular and hyperbolic tangents through paired arguments.
import type { Formula as F } from "./logarithmic.ts";
import { SparseRing } from "./sparse.ts";
import { expand } from "./polynomial-primitive.ts";
import {
  plusF as add,
  minusF as sub,
  timesF as mul,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const pos = (x: F): F => ["Greater", x, 0],
  ln = (x: F): F => ["Ln", x],
  neg = (x: F) => mul(-1, x);
const hasX = (x: F): boolean =>
  x === "x" || (typeof x === "object" && x.slice(1).some(hasX));
const pair = (f: F): [F, F][] =>
  typeof f === "object" && f.length === 3
    ? [
        [f[1], f[2]],
        [f[2], f[1]],
      ]
    : [];
export function logPolylogMoments(input: F, parameters: readonly string[]) {
  const ring = new SparseRing(["x", ...parameters], "lex"),
    g = new Map<string, F>();
  const guard = (f: F) => g.set(JSON.stringify(f), f);
  const scalar = (f: F) => !hasX(f) && expand(ring, f) !== undefined;
  const factors: F[] = [];
  let inverseX = 0,
    coeff: F = 1;
  function collect(f: F, sign = 1): boolean {
    if (
      typeof f === "object" &&
      ["Multiply", "Divide"].includes(f[0]) &&
      f.length === 3
    )
      return (
        collect(f[1], sign) && collect(f[2], f[0] === "Divide" ? -sign : sign)
      );
    if (f === "x") {
      inverseX -= sign;
      return true;
    }
    if (
      typeof f === "object" &&
      f[0] === "Power" &&
      f[1] === "x" &&
      f[2] === -1
    ) {
      inverseX += sign;
      return true;
    }
    if (scalar(f)) {
      if (sign < 0) guard(["NotEqual", f, 0]);
      coeff = sign > 0 ? mul(coeff, f) : div(coeff, f);
      return true;
    }
    if (sign < 0) return false;
    factors.push(f);
    return true;
  }
  if (
    !collect(input) ||
    inverseX !== 1 ||
    factors.length < 1 ||
    factors.length > 2
  )
    return;
  type Atom = { a: F; b: F; h: string; u: F };
  function atom(f: F): Atom | undefined {
    if (typeof f !== "object") return;
    if (["Ln", "Arctan", "Arctanh"].includes(f[0]) && f.length === 2)
      return { a: 0, b: 1, h: f[0], u: f[1] };
    if (f[0] === "Add" || f[0] === "Multiply")
      for (const [k, v] of pair(f))
        if (scalar(k)) {
          const q = atom(v);
          if (q)
            return f[0] === "Add"
              ? { ...q, a: add(k, q.a) }
              : { ...q, a: mul(k, q.a), b: mul(k, q.b) };
        }
  }
  function monomial(f: F): { c: F; n: F } | undefined {
    if (f === "x") return { c: 1, n: 1 };
    if (typeof f !== "object") return;
    if (f[0] === "Power" && f[1] === "x" && scalar(f[2]))
      return { c: 1, n: f[2] };
    if (f[0] === "Multiply")
      for (const [c, v] of pair(f))
        if (scalar(c)) {
          const m = monomial(v);
          if (m) return { c: mul(c, m.c), n: m.n };
        }
  }
  const atoms = factors.map(atom);
  if (atoms.some((x) => x === undefined)) return;
  let W: F = 1,
    slope: F = 0,
    primitiveW: F = ln("x"),
    other = atoms[0]!;
  guard(pos("x"));
  if (atoms.length === 2) {
    const i = atoms.findIndex((q) => q?.h === "Ln" && monomial(q.u));
    if (i < 0) return;
    const w = atoms[i]!,
      { c, n } = monomial(w.u)!;
    guard(pos(c));
    W = add(w.a, mul(w.b, ln(w.u)));
    slope = mul(w.b, n);
    primitiveW = add(
      mul(add(w.a, mul(w.b, ln(c))), ln("x")),
      mul(div(slope, 2), pow(ln("x"), 2)),
    );
    other = atoms[1 - i]!;
  }
  // Integral of W log(1-z) dx/x for z proportional to x^n.
  const D = (z: F, n: F): F =>
    sub(
      div(mul(slope, ["PolyLog", 3, z]), pow(n, 2)),
      div(mul(W, ["PolyLog", 2, z]), n),
    );
  let n: F, primitive: F;
  if (other.h === "Ln") {
    let a: F = 0,
      b: F = 0,
      scale: F = 1,
      exponent: F = 1,
      core = other.u;
    if (typeof core === "object" && core[0] === "Multiply") {
      const term = pair(core).find(([s]) => scalar(s));
      if (term) {
        scale = term[0];
        core = term[1];
      }
    }
    if (typeof core === "object" && core[0] === "Power" && scalar(core[2])) {
      exponent = core[2];
      core = core[1];
    }
    if (typeof core !== "object" || core[0] !== "Add") return;
    const term = pair(core).find(([s]) => scalar(s));
    if (!term) return;
    const m = monomial(term[1]);
    if (!m) return;
    a = term[0];
    b = m.c;
    n = m.n;
    guard(pos(scale));
    guard(pos(a));
    guard(pos(core));
    const z = neg(div(mul(b, ["Power", "x", n]), a));
    primitive = add(
      mul(add(ln(scale), mul(exponent, ln(a))), primitiveW),
      mul(exponent, D(z, n)),
    );
  } else {
    const m = monomial(other.u);
    if (!m) return;
    n = m.n;
    if (other.h === "Arctanh") {
      guard(pos(add(1, other.u)));
      guard(pos(sub(1, other.u)));
    }
    const i: F = other.h === "Arctan" ? "ImaginaryUnit" : 1;
    const z = mul(i, other.u);
    primitive = div(sub(D(neg(z), n), D(z, n)), mul(2, i));
  }
  const original: F = [other.h, other.u];
  if (typeof n !== "number")
    primitive = [
      "Which",
      ["Equal", n, 0],
      mul(original, primitiveW),
      "True",
      primitive,
    ];
  else if (n === 0) primitive = mul(original, primitiveW);
  const value = mul(
    coeff,
    add(mul(other.a, primitiveW), mul(other.b, primitive)),
  );
  const premises = [...g.values()].map((f, i) => ({
    id: "polylog-moment-" + i,
    expression: mathExpression(f),
  }));
  return {
    method: "integrate logarithmic moments using the polylogarithm derivative",
    premises,
    value: () => value,
    assess(f: F): Verdict {
      if (JSON.stringify(f) !== JSON.stringify(value))
        return {
          status: "unchecked",
          open: ["polylogarithm_moment"],
          reason:
            "The submitted logarithmic moment differs from the checked formula.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "In the coordinate log(x) the weight W is affine. The derivative of Li_s(z) is n Li_(s−1)(z) in that coordinate, and Li_1(z) is −log(1−z). The Li₂ terms from differentiating the weight cancel against the Li₃ derivative. The logarithm splits on positive bases, or the two logarithms of 1±z give the chosen real inverse tangent. The constant phase n=0 integrates separately.",
        artifact: { weight: W, logarithmicSlope: slope, phaseDegree: n },
      };
    },
  };
}
