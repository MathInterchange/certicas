// A source pole fixes the sign of the transverse coordinate on a component.
// The interior beta chart also covers nonpositive integral moment indices.
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  coefficientX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import type { Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import type { Verdict } from "./trace.ts";
const mul = (a: Formula, b: Formula): Formula =>
  a === 1 ? b : b === 1 ? a : ["Multiply", a, b];
const sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b];
const pow = (v: Formula, n: Formula): Formula => ["Power", v, n];
const side = (v: Formula): Formula => ["Divide", v, ["Sqrt", pow(v, 2)]];
const names = ["Sin", "Cos", "Csc", "Sec", "Tan", "Cot"];
type Dilation = {
  degrees: SparsePolynomial[];
  holes: boolean[];
  zeros: boolean[];
  at: (s: Formula, c: Formula) => Formula;
};
export function parametricCircularBeta(
  input: Formula,
  params: readonly string[],
) {
  const ring = new SparseRing(["x", ...params], "lex");
  const zero = ring.constant(0),
    one = ring.constant(1);
  let angle: Formula | undefined,
    symbolic = false;
  const guards: Formula[] = [];
  function read(v: Formula): Dilation | undefined {
    const raw = expand(ring, v);
    if (raw?.terms.every(([e]) => e[0] === 0))
      return {
        degrees: [zero, zero],
        holes: [false, false],
        zeros: [false, false],
        at: () => v,
      };
    if (typeof v !== "object") return;
    if (v.length === 2 && names.includes(v[0])) {
      if (angle !== undefined && JSON.stringify(angle) !== JSON.stringify(v[1]))
        return;
      angle = v[1];
      const h = names.indexOf(v[0]),
        axis = h % 2,
        reciprocal = h === 2 || h === 3,
        ratio = h >= 4;
      const d = [0, 0];
      d[axis] = reciprocal ? -1 : 1;
      if (ratio) d[1 - axis] = -1;
      if (d.includes(-1))
        guards.push(["NotEqual", [d[0] === -1 ? "Sin" : "Cos", angle], 0]);
      return {
        degrees: d.map((n) => ring.constant(n)),
        holes: d.map((n) => n < 0),
        zeros: d.map((n) => n > 0),
        at: (s, c) => {
          const w = [s, c];
          return reciprocal
            ? ["Divide", 1, w[axis]]
            : ratio
              ? ["Divide", w[axis], w[1 - axis]]
              : w[axis];
        },
      };
    }
    if (v.length === 3 && (v[0] === "Multiply" || v[0] === "Divide")) {
      const l = read(v[1]),
        r = read(v[2]);
      if (!l || !r) return;
      const inverse = v[0] === "Divide";
      if (inverse) guards.push(["NotEqual", v[2], 0]);
      return {
        degrees: l.degrees.map((d, i) =>
          inverse ? d.sub(r.degrees[i]) : d.add(r.degrees[i]),
        ),
        holes: l.holes.map(
          (h, i) => h || r.holes[i] || (inverse && r.zeros[i]),
        ),
        zeros: l.zeros.map((z, i) => z || (!inverse && r.zeros[i])),
        at: (s, c) => [v[0], l.at(s, c), r.at(s, c)],
      };
    }
    if (v[0] !== "Power" && v[0] !== "Sqrt") return;
    const exponent: Formula = v[0] === "Sqrt" ? ["Divide", 1, 2] : v[2],
      E = expand(ring, exponent);
    if (!E || E.terms.some(([e]) => e[0] > 0)) return;
    const base = read(v[1]);
    if (!base) return;
    const constant = E.terms.every(([e]) => e.every((k) => k === 0)),
      [n, d] = E.terms[0]?.[1] ?? [0n, 1n];
    symbolic ||= !constant;
    if (!constant) guards.push(["Element", v, "Reals"]);
    else if (d % 2n === 0n || n < 0n)
      guards.push([
        d % 2n === 0n ? (n < 0n ? "Greater" : "GreaterEqual") : "NotEqual",
        v[1],
        0,
      ]);
    return {
      degrees: base.degrees.map((q) => q.mul(E)),
      holes: base.holes.map(
        (h, i) => h || (constant && n < 0n && base.zeros[i]),
      ),
      zeros: base.zeros.map((z) => constant && n > 0n && z),
      at: (s, c) => pow(base.at(s, c), exponent),
    };
  }
  const f = read(input);
  if (!f || angle === undefined || !symbolic || !f.holes.some(Boolean)) return;
  const phase = expand(ring, angle);
  if (!phase || phase.terms.some(([e]) => e[0] > 1)) return;
  const slope = polynomialFormula(coefficientX(phase, 1));
  if (slope === undefined) return;
  const axis = f.holes[1] ? 0 : 1,
    orientation = axis === 0 ? 1 : -1;
  const w: Formula[] = [
      ["Sin", angle],
      ["Cos", angle],
    ],
    y = w[axis],
    transverse = w[1 - axis],
    u = pow(y, 2);
  const a = f.degrees[axis].add(one).scale([1n, 2n]),
    b = f.degrees[1 - axis].add(one).scale([1n, 2n]);
  const A = polynomialFormula(a),
    B = polynomialFormula(b),
    next = polynomialFormula(a.add(one)),
    twice = polynomialFormula(a.scale([2n, 1n]));
  if (
    A === undefined ||
    B === undefined ||
    next === undefined ||
    twice === undefined
  )
    return;
  const sw = side(transverse),
    sy = side(y);
  const onAxis = (v: Formula) => (axis === 0 ? f.at(v, sw) : f.at(sw, v));
  const regular = mul(
    mul(orientation, sw),
    mul(
      onAxis(y),
      mul(y, ["Divide", ["Hypergeometric2F1", sub(1, B), A, next, u], twice]),
    ),
  );
  // Put t=1/2+(u-1/2)r in the difference of two incomplete beta integrals.
  const half: Formula = ["Divide", 1, 2],
    delta = sub(u, half),
    z = mul(2, delta);
  const midpoint = mul(
    mul(orientation, mul(sy, sw)),
    mul(
      onAxis(sy),
      mul(
        half,
        mul(
          pow(half, sub(["Add", A, B], 2)),
          mul(delta, [
            "AppellF1",
            1,
            sub(1, A),
            sub(1, B),
            2,
            ["Negate", z],
            z,
          ]),
        ),
      ),
    ),
  );
  const direct =
    typeof A === "number"
      ? A > 0
        ? regular
        : midpoint
      : (["Which", ["Greater", A, 0], regular, "True", midpoint] as Formula);
  // For -1 < B < 0 the complementary Gauss series has regular
  // denominator 1+B. Match it to the same primitive at u=1/2.
  function moment(j: Formula, k: Formula, z: Formula): Formula {
    return mul(pow(z, j), [
      "Divide",
      ["Hypergeometric2F1", sub(1, k), j, ["Add", 1, j], z],
      mul(2, j),
    ]);
  }
  const first: Formula = [
    "Which",
    ["Greater", A, 0],
    moment(A, B, half),
    "True",
    0,
  ];
  const offset: Formula = ["Add", first, moment(B, A, half)];
  const tail = mul(
    mul(orientation, mul(sy, sw)),
    mul(onAxis(sy), sub(offset, moment(B, A, pow(transverse, 2)))),
  );
  const complement: Formula = ["Which", ["Equal", y, 0], 0, "True", tail];
  const branch: Formula = [
    "Which",
    ["Greater", 0, mul(B, ["Add", B, 1])],
    complement,
    "True",
    direct,
  ];
  const moving: Formula = ["Divide", branch, slope],
    stationary = mul("x", input);
  const F: Formula =
    typeof slope === "number"
      ? slope === 0
        ? stationary
        : moving
      : ["Which", ["Equal", slope, 0], stationary, "True", moving];
  const premises = [
    ...new Map(guards.map((g) => [JSON.stringify(g), g])).values(),
  ].map((g, i) => ({
    id: "parametric-wave-domain-" + (1 + i),
    expression: mathExpression(g),
  }));
  return {
    method: "real beta moments between the original circular poles",
    value: () => structuredClone(F),
    premises,
    assess(v: Formula): Verdict {
      if (JSON.stringify(v) !== JSON.stringify(F))
        return {
          status: "unchecked",
          reason: "The submitted pole chart or beta parameters differ.",
          open: ["parametric_beta_derivative"],
        };
      return {
        status: "proven",
        used: premises.map((p) => p.id),
        reason:
          "Positive dilation of the two axes gives the exact exponents while keeping the original signed bases. A source pole fixes the transverse sign. For A>0 the beta primitive extends through any admitted coordinate zero. For A≤0 the negative total degree excludes that zero on the interior of a nonzero component. Substitution from 1/2 to u gives an Appell integral with fixed positive Euler parameters 1 and 2, including at the logarithmic resonances. For −1<B<0 the complementary beta series uses the transverse square and matches the same value at the midpoint. The slope-zero branch has constant integrand.",
        artifact: {
          angle,
          slope,
          coordinate: y,
          transverse,
          indices: [A, B],
          interiorAnchor: half,
          identity: "https://dlmf.nist.gov/16.15.E1",
        },
      };
    },
  };
}
