// Binomial differentials on the positive ray, with exact elementary substitutions.
import { type Formula as F, numberValue } from "./logarithmic.ts";
import {
  rational,
  plus,
  times,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import {
  plusF as add0,
  minusF as sub,
  timesF as mul0,
  overF as div,
  powerF as pow,
} from "./laurent-poles.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const same = (a: F, b: F) => JSON.stringify(a) === JSON.stringify(b);
const hasX = (v: F): boolean =>
  v === "x" || (typeof v === "object" && v.slice(1).some(hasX));
function exact(v: F): Rational | undefined {
  if (typeof v === "number" && Number.isSafeInteger(v)) return [BigInt(v), 1n];
  if (typeof v !== "object") return;
  const [h, a, b] = v,
    u = exact(a);
  if (!u) return;
  if (h === "Negate") return [-u[0], u[1]];
  const w = b === undefined ? undefined : exact(b);
  if (!w) return;
  if (h === "Add") return plus(u, w);
  if (h === "Subtract") return plus(u, [-w[0], w[1]]);
  if (h === "Multiply") return times(u, w);
  if (h === "Divide" && w[0]) return times(u, rational(w[1], w[0]));
}
const simplify = (v: F): F => {
  const q = exact(v);
  return q ? numberValue(q) : v;
};
const mul = (a: F, b: F): F => simplify(mul0(a, b)),
  add = (a: F, b: F): F => simplify(add0(a, b));
const power = (a: F, b: F): F => (b === 0 ? 1 : b === 1 ? a : ["Power", a, b]);
const zeroCase = (q: F, y: F, n: F): F =>
  typeof q === "number"
    ? q === 0
      ? y
      : n
    : ["Which", ["Equal", q, 0], y, "True", n];
const oneMon = (x: F, e: F): F => {
  const d = add(e, 1);
  return zeroCase(d, ["Ln", x], div(power(x, d), d));
};
const positive = (v: F): F => ["Greater", v, 0];
type Mon = { c: F; e: F };
export function chebyshevDifferential(input: F, parameters: readonly string[]) {
  const guards = new Map<string, F>(),
    put = (f: F) => guards.set(JSON.stringify(f), f);
  if (parameters.includes("poleCoordinate")) return;
  const constant = (v: F): boolean => {
    if (typeof v === "number") return Number.isSafeInteger(v);
    if (typeof v === "string") return parameters.includes(v);
    if (v.length === 2 && v[0] === "Negate") return constant(v[1]);
    if (
      v.length !== 3 ||
      !["Add", "Subtract", "Multiply", "Divide", "Power"].includes(v[0]) ||
      !constant(v[1]) ||
      !constant(v[2])
    )
      return false;
    if (v[0] === "Divide" && v[2] === 0) return false;
    if (v[0] === "Divide" && typeof v[2] !== "number")
      put(["NotEqual", v[2], 0]);
    if (v[0] === "Power" && !(typeof v[2] === "number" && v[2] > 0))
      put(positive(v[1]));
    return true;
  };
  function combine(items: Mon[]): Mon[] {
    const acc = new Map<string, Mon>();
    for (const m of items) {
      const k = JSON.stringify(m.e);
      const old = acc.get(k);
      acc.set(k, { c: old ? add(old.c, m.c) : m.c, e: m.e });
    }
    return [...acc.values()].filter((m) => m.c !== 0);
  }
  function product(a: Mon[], b: Mon[]): Mon[] | undefined {
    if (a.length * b.length > 48) return;
    return combine(
      a.flatMap((x) => b.map((y) => ({ c: mul(x.c, y.c), e: add(x.e, y.e) }))),
    );
  }
  function terms(f: F): Mon[] | undefined {
    if (f === "x") return [{ c: 1, e: 1 }];
    if (!hasX(f)) return constant(f) ? [{ c: f, e: 0 }] : undefined;
    if (typeof f !== "object") return;
    const [h, a, b] = f,
      A = terms(a);
    if (!A) return;
    if (h === "Negate") return A.map((m) => ({ ...m, c: mul(-1, m.c) }));
    if (h === "Sqrt" || (h === "Power" && constant(b))) {
      const e = h === "Sqrt" ? (["Divide", 1, 2] as F) : simplify(b);
      if (A.length === 1) {
        const m = A[0];
        if (m.c !== 1 && !(typeof e === "number" && e > 0)) put(positive(m.c));
        return [{ c: m.c === 1 ? 1 : power(m.c, e), e: mul(m.e, e) }];
      }
      if (typeof e !== "number" || !Number.isInteger(e) || e < 1 || e > 6)
        return;
      let v: Mon[] | undefined = [{ c: 1, e: 0 }];
      for (let j = 0; j < e; j++) {
        v = product(v, A);
        if (!v) return;
      }
      return v;
    }
    if (
      f.length !== 3 ||
      !["Add", "Subtract", "Multiply", "Divide"].includes(h)
    )
      return;
    const B = terms(b);
    if (!B) return;
    if (h === "Add" || h === "Subtract")
      return combine([
        ...A,
        ...B.map((m) => ({ ...m, c: h === "Add" ? m.c : mul(-1, m.c) })),
      ]);
    if (h === "Multiply") return product(A, B);
    if (h === "Divide" && B.length === 1) {
      const m = B[0];
      put(["NotEqual", b, 0]);
      return A.map((z) => ({ c: div(z.c, m.c), e: add(z.e, mul(-1, m.e)) }));
    }
  }
  let base: Mon[] | undefined,
    p: F = 0,
    weight: Mon[] = [{ c: 1, e: 0 }];
  function read(f: F, k: number): boolean {
    if (
      typeof f === "object" &&
      ["Multiply", "Divide"].includes(f[0]) &&
      f.length === 3
    ) {
      if (f[0] === "Divide") put(["NotEqual", f[2], 0]);
      return read(f[1], k) && read(f[2], f[0] === "Divide" ? -k : k);
    }
    if (
      typeof f === "object" &&
      (f[0] === "Sqrt" || (f[0] === "Power" && constant(f[2])))
    ) {
      if (f[0] === "Power" && f[2] === -1) {
        put(["NotEqual", f[1], 0]);
        return read(f[1], -k);
      }
      const e = mul(k, f[0] === "Sqrt" ? ["Divide", 1, 2] : f[2]);
      if (!(typeof e === "number" && e >= 0 && e <= 6) && !base) {
        const w = terms(f[1]);
        if (w?.length === 2) {
          base = w;
          p = e;
          return true;
        }
      }
    }
    const m = terms(k === 1 ? f : power(f, -1));
    if (!m) return false;
    const w = product(weight, m);
    if (!w) return false;
    weight = w;
    return true;
  }
  if (!read(input, 1) || !base || !weight.length) return;
  let [u, v] = base as Mon[];
  if (
    v.e === 0 ||
    (typeof v.e === "number" && typeof u.e === "number" && v.e < u.e)
  )
    [u, v] = [v, u];
  const a = u.c,
    b = v.c,
    n = add(v.e, mul(-1, u.e)),
    bin = add(a, mul(b, power("x", n)));
  put(positive("x"));
  put(positive(bin));
  const t = "poleCoordinate",
    fn = (z: F): F => ["Function", z, t],
    records: object[] = [];
  function fractionMoment(
    ex: number,
    ep: number,
    base: F,
    root: F,
    scale: F,
  ): F {
    const un = pow(t, Math.max(ex, 0)),
      ud = pow(t, Math.max(-ex, 0)),
      qn = pow(base, Math.max(ep, 0)),
      qd = pow(base, Math.max(-ep, 0));
    return mul(scale, [
      "LaurentPoleSum",
      fn(mul(un, qn)),
      fn(mul(ud, qd)),
      root,
    ]);
  }
  let value: F = 0;
  for (const w of weight) {
    const m = add(w.e, mul(u.e, p)),
      m1 = add(m, 1);
    const q = simplify(div(m1, n)),
      K = add(q, p),
      P = exact(p),
      Q = exact(q),
      S = exact(K);
    let generic: F;
    if (P && Q && (P[1] === 1n || Q[1] === 1n || S?.[1] === 1n)) {
      if (
        [P[0], P[1], Q[0], Q[1], S?.[0] ?? 0n].some((k) => k > 60n || k < -60n)
      )
        return;
      const s = Number(P[1]),
        j = Number(P[0]) + s - 1;
      if (Q[1] === 1n) {
        const i = Number(Q[0]);
        generic = fractionMoment(
          j,
          i - 1,
          sub(pow(t, s), a),
          power(bin, numberValue(rational(1n, P[1]))),
          div(s, mul(n, power(b, i))),
        );
      } else if (S?.[1] === 1n) {
        const k = Number(S[0]);
        generic = fractionMoment(
          j,
          -k - 1,
          sub(pow(t, s), b),
          power(div(bin, power("x", n)), numberValue(rational(1n, P[1]))),
          div(mul(-s, power(a, k)), n),
        );
      } else {
        const M = exact(m),
          N = exact(n);
        if (!M || !N) return;
        // A shared root denominator clears both exponent denominators.
        const common = M[1] * rational(N[1], M[1])[0];
        if (common > 32n) return;
        const l = Number(common),
          nPower = N[0] * (common / N[1]);
        const xPower =
          M[0] * (common / M[1]) +
          common -
          1n +
          (nPower < 0n ? nPower * P[0] : 0n);
        if (nPower < -128n || nPower > 128n || xPower < -128n || xPower > 128n)
          return;
        const T = pow(t, Number(nPower < 0n ? -nPower : nPower));
        generic = fractionMoment(
          Number(xPower),
          Number(P[0]),
          nPower < 0n ? add(mul(a, T), b) : add(a, mul(b, T)),
          power("x", ["Divide", 1, l]),
          l,
        );
      }
      records.push({
        m,
        n,
        p,
        q,
        pPlusQ: K,
        elementary: true,
        criterion: "Chebyshev",
      });
    } else {
      // The integrated series divides by q+j, j>=0. Only nonpositive integers resonate.
      if (!Q) {
        put([
          "Or",
          ["Equal", n, 0],
          ["Equal", b, 0],
          ["Equal", a, 0],
          positive(q),
          ["Not", ["Element", q, "Integers"]],
        ]);
      } else if (Q[1] === 1n && Q[0] <= 0n) return;
      put(
        typeof a === "number" && a > 0
          ? positive(a)
          : ["Or", ["Equal", n, 0], ["Equal", a, 0], positive(a)],
      );
      const z = mul(-1, div(mul(b, power("x", n)), a));
      generic = div(
        mul(mul(power("x", m1), power(a, p)), [
          "Hypergeometric2F1",
          mul(-1, p),
          q,
          add(1, q),
          z,
        ]),
        m1,
      );
      records.push({
        m,
        n,
        p,
        q,
        pPlusQ: K,
        ...(P && Q
          ? {
              elementary: false,
              criterion: "Chebyshev",
              nonzero: [a, b, n, w.c],
              coefficient: w.c,
            }
          : {}),
      });
    }
    const flat = zeroCase(
      n,
      mul(power(add(a, b), p), oneMon("x", m)),
      zeroCase(
        b,
        mul(power(a, p), oneMon("x", m)),
        zeroCase(a, mul(power(b, p), oneMon("x", add(m, mul(n, p)))), generic),
      ),
    );
    value = add(value, mul(w.c, flat));
  }
  const premises = [...guards.values()].map((g, i) => ({
    id: "binomial-domain-" + i,
    expression: mathExpression(g),
  }));
  return {
    method:
      "integrate binomial differentials by Chebyshev substitution or the Gauss identity",
    premises,
    value: () => value,
    assess(f: F): Verdict {
      if (!same(f, value))
        return {
          status: "unchecked",
          open: ["binomial_pullback"],
          reason:
            "The submitted coordinate or coefficient differs from the checked moment.",
        };
      return {
        status: "proven",
        used: premises.map((v) => v.id),
        reason:
          "Positive bases permit the monomial expansion. Write q=(m+1)/n. For rational exponents and nonzero a,b,n the three integer tests on p,q,p+q are Chebyshev’s necessary and sufficient conditions for each individual moment. The rational changes use x^(1/l), (a+b x^n)^(1/s), or ((a+b x^n)/x^n)^(1/s). Otherwise the Gauss coefficients integrate the binomial series and its derivative extends on z<1. Constant and monomial degeneracies use the power or logarithm rule.",
        artifact: { moments: records },
      };
    },
  };
}
