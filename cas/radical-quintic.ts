import { SparseRing } from "./sparse.ts";
import { expand, renameAtoms } from "./polynomial-primitive.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import {
  one,
  plus,
  times,
  rational,
  format,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const add = (a: Formula, b: Formula): Formula => ["Add", a, b];
const power = (a: Formula, k: number): Formula =>
  k === 0 ? 1 : k === 1 ? a : ["Power", a, k];
const qp = (a: Rational, k: number): Rational => [
  a[0] ** BigInt(k),
  a[1] ** BigInt(k),
];
const divided = (a: Rational, b: Rational) => times(a, rational(b[1], b[0]));
// Rational witnesses are sufficient. Search a bounded set of reduced c, then
// recover the unique scale from b/a, and verify both coefficients exactly.
function parameters(a: Rational, b: Rational) {
  if (!a[0] || !b[0]) return;
  for (let den = 1; den <= 6; den++)
    for (let num = 0; num <= 12; num++) {
      const c = rational(BigInt(num), BigInt(den));
      if (c[1] !== BigInt(den)) continue;
      const D = plus(one, times(c, c));
      for (const eps of [1, -1]) {
        const A = divided(
          times([5n, 1n], plus([3n, 1n], times([BigInt(-4 * eps), 1n], c))),
          D,
        );
        const B = divided(
          times([-4n, 1n], plus([BigInt(11 * eps), 1n], times([2n, 1n], c))),
          D,
        );
        if (!A[0] || !B[0]) continue;
        const e = divided(times(b, A), times(a, B));
        if (
          format(times(A, qp(e, 4))) === format(a) &&
          format(times(B, qp(e, 5))) === format(b)
        )
          return { c, D, e, eps };
      }
    }
}
function fourRadicals(D: Rational, eps: number): Formula[] {
  const d = numberValue(D),
    s: Formula = ["Sqrt", d],
    signed = mul(eps, s);
  const m: Formula = ["Sqrt", ["Subtract", d, signed]],
    p: Formula = ["Sqrt", add(d, signed)];
  const v1 = add(s, m),
    v2: Formula = ["Negate", add(s, p)],
    v3: Formula = ["Subtract", p, s],
    v4: Formula = ["Subtract", s, m];
  function fifth(v: Formula, w: Formula, sign: number): Formula {
    const radicand: Formula = [
      "Divide",
      mul(power(v, 2), w),
      numberValue(times(D, D)),
    ];
    // Use the real fifth root even for negative arguments.
    return sign > 0
      ? ["Root", radicand, 5]
      : ["Negate", ["Root", ["Negate", radicand], 5]];
  }
  return [
    fifth(v1, v3, eps),
    fifth(v3, v4, eps),
    fifth(v2, v1, 1),
    fifth(v4, v2, -1),
  ];
}
export function radicalQuintic(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "requiredForm"].includes(k),
    ) ||
    (source.premises !== undefined &&
      JSON.stringify(source.premises) !== "[]") ||
    (source.requiredForm !== undefined &&
      source.requiredForm !== "all roots in radicals")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Solve", 2) || !node(cmd[1], "Equal", 2)) return;
  const x = cmd[2];
  if (
    typeof x !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(x) ||
    JSON.stringify(source.domains) !== JSON.stringify({ [x]: "complex" })
  )
    return;
  const p = expand(new SparseRing([x], "lex"), [
    "Subtract",
    cmd[1][1],
    cmd[1][2],
  ]);
  if (!p || p.terms.map(([[j]]) => j).join() !== "5,1,0") return;
  const lead = p.terms[0][1],
    a = divided(p.terms[1][1], lead),
    b = divided(p.terms[2][1], lead);
  const witness = parameters(a, b);
  if (!witness) return;
  const { c, D, e, eps } = witness,
    discriminant = plus(
      times([256n, 1n], qp(a, 5)),
      times([3125n, 1n], qp(b, 4)),
    );
  if (!discriminant[0]) return;
  const u = fourRadicals(D, eps),
    sqrt5: Formula = ["Sqrt", 5];
  const omega: Formula = [
    "Divide",
    add(
      ["Subtract", sqrt5, 1],
      mul("ImaginaryUnit", ["Sqrt", add(10, mul(2, sqrt5))]),
    ),
    4,
  ];
  const names = ["U1", "U2", "U3", "U4"],
    R = new SparseRing(["W", ...names], "lex");
  const atoms = new Map<string, Formula>(
    u.map((t, i) => [JSON.stringify(t), names[i]]),
  );
  atoms.set(JSON.stringify(omega), "W");
  const roots: Formula[] = Array.from({ length: 5 }, (_, j) =>
    mul(
      numberValue(e),
      u.map((t, i) => mul(t, power(omega, ((i + 1) * j) % 5))).reduce(add),
    ),
  );
  // Canonical coefficients modulo W^4+W^3+W²+W+1. U_j are
  // left formal: proving equality here also proves it after specialization.
  function normalized(v: Formula) {
    const poly = expand(R, renameAtoms(v, atoms));
    if (!poly) return;
    return R.fromTerms(
      poly.terms.flatMap(([[k, ...rest], q]) =>
        k % 5 === 4
          ? [0, 1, 2, 3].map(
              (i) => [[i, ...rest], format([-q[0], q[1]])] as const,
            )
          : [[[k % 5, ...rest], format(q)] as const],
      ),
    );
  }
  const signatures = Array.from({ length: 5 }, (_, j) => {
    let q = R.constant(0);
    for (let i = 0; i < 4; i++) {
      const k = ((i + 1) * j) % 5,
        U = R.generator(names[i]),
        W = R.generator("W");
      if (k === 4) {
        for (let h = 0; h < 4; h++) q = q.sub(U.mul(W.pow(h)));
      } else q = q.add(U.mul(W.pow(k)));
    }
    return q.scale(e);
  });
  function assess(v: Formula): Verdict {
    const raw = translate(v),
      remaining = {
        status: "unchecked" as const,
        reason:
          "The candidate leaves a radical branch or the complete quintic orbit unresolved.",
        open: ["five_exact_radical_branches"],
      };
    if (!Array.isArray(raw) || !["Set", "List"].includes(raw[0]))
      return remaining;
    const covered = new Set<number>();
    for (const root of raw.slice(1)) {
      const q = normalized(root);
      if (!q) return remaining;
      const j = signatures.findIndex((t) => t.equals(q));
      if (j < 0) return remaining;
      covered.add(j);
    }
    if (covered.size !== 5) return remaining;
    return {
      status: "proven",
      reason:
        "The exact monic coefficients satisfy the rational parametrization of the solvable trinomial. The Spearman–Williams factorization gives five cyclotomic sums with real fifth-root branches. Each submitted radical sum reduces to its orbit element modulo Φ₅. All five occur and the discriminant is nonzero.",
      artifact: {
        a: format(a),
        b: format(b),
        c: format(c),
        epsilon: eps,
        scale: format(e),
        D: format(D),
        discriminant: format(discriminant),
        covered: [...covered].sort(),
        reference:
          "https://people.math.carleton.ca/~williams/papers/pdf/185.pdf",
        equations: [12, 13, 14, 15, 16],
      },
    };
  }
  return { value: ["Set", ...roots], assess, domains: { [x]: "complex" } };
}
