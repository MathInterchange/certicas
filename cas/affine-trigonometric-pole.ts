import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  expand,
  renameAtoms,
  polynomialFormula,
  differentiateAxis,
  coefficientX,
} from "./polynomial-primitive.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { mathExpression } from "./mathjson.ts";
import {
  format,
  plus,
  rational,
  times,
  zero,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import type { Verdict } from "./trace.ts";

const add = (a: Formula, b: Formula): Formula => ["Add", a, b],
  sub = (a: Formula, b: Formula): Formula => ["Subtract", a, b],
  mul = (a: Formula, b: Formula): Formula => ["Multiply", a, b],
  div = (a: Formula, b: Formula): Formula => ["Divide", a, b];
const eq = (a: Formula, b: Formula) => JSON.stringify(a) === JSON.stringify(b);
const inv = (q: Rational) => rational(q[1], q[0]);
const neg = (q: Rational): Rational => [-q[0], q[1]];
const logAbs = (u: Formula): Formula => div(["Ln", ["Power", u, 2]], 2);
function angleOf(f: Formula): Formula | undefined {
  if (typeof f !== "object") return;
  if ((f[0] === "Sin" || f[0] === "Cos") && f.length === 2) return f[1];
  for (const a of f.slice(1)) {
    const t = angleOf(a);
    if (t !== undefined) return t;
  }
}
const choose = (test: Formula, yes: Formula, no: Formula): Formula => [
  "Which",
  test,
  yes,
  "True",
  no,
];
const square = (f: Formula): Formula => ["Power", f, 2];

// Independent identities for the three discriminant cases. Here S is the
// signed square root in the arctangent or the positive root in the log.
function verifyReciprocalCharts() {
  const ring = new SparseRing(["A", "L", "S"], "lex"),
    [a, l, s] = ring.variables.map((v) => ring.generator(v));
  const d = a.add(l),
    den = d.add(s);
  const t2 = a.pow(2).sub(s.pow(2)).sub(l.pow(2)),
    norm = den.pow(2).add(t2);
  const atanResidual = d
    .mul(norm.sub(den.mul(l).add(t2).scale([2n, 1n])))
    .sub(s.mul(norm));
  // For the logarithm, the coefficient of T is R²−a²−S²; the
  // constant coefficient divided by S is D·L+T²−R²−aL.
  const radius = a.pow(2).add(s.pow(2)),
    tangentSquared = radius.sub(l.pow(2));
  const logOdd = radius.sub(a.pow(2)).sub(s.pow(2));
  const logEven = d.mul(l).add(tangentSquared).sub(radius).sub(a.mul(l));
  const repeated = d
    .mul(l)
    .add(a.pow(2).sub(l.pow(2)))
    .sub(a.mul(d));
  return [atanResidual, logOdd, logEven, repeated].every(
    (q) => q.terms.length === 0,
  );
}
function symbolicPole(
  input: Formula,
  D: Formula,
  theta: Formula,
  slope: Formula,
  den: SparsePolynomial,
  num: SparsePolynomial,
  parameters: readonly string[],
  order: number,
) {
  const component = (p: SparsePolynomial, i: number, j: number) =>
    new SparsePolynomial(
      p.ring,
      p.terms
        .filter(([e]) => e[0] === i && e[1] === j)
        .map(([e, q]) => [[0, 0, ...e.slice(2)], q]),
    );
  const [A, B, C, P, U, V] = [
    component(den, 0, 0),
    component(den, 1, 0),
    component(den, 0, 1),
    component(num, 0, 0),
    component(num, 1, 0),
    component(num, 0, 1),
  ];
  const r = B.pow(2).add(C.pow(2));
  if (!r.terms.length) return;
  const disc = A.pow(2).sub(r),
    parallel = U.mul(B).add(V.mul(C)),
    cross = V.mul(B).sub(U.mul(C)),
    residue = P.mul(r).sub(A.mul(parallel));
  const polys = [A, B, C, P, U, V, r, disc, parallel, cross, residue].map((p) =>
    polynomialFormula(p),
  );
  if (polys.some((v) => v === undefined)) return;
  const [a, b, c, p, u, v, r2, delta, along, across, weight] =
    polys as Formula[];
  const sin: Formula = ["Sin", theta],
    cos: Formula = ["Cos", theta],
    L = add(mul(b, cos), mul(c, sin)),
    T = sub(mul(b, sin), mul(c, cos));
  const greater = (x: Formula): Formula => ["Greater", x, 0],
    zeroGuard = (x: Formula): Formula => ["Equal", x, 0];
  const sqrt: Formula = ["Sqrt", delta],
    s = choose(greater(a), sqrt, ["Negate", sqrt]),
    other: Formula = ["Sqrt", ["Negate", delta]];
  const atan = div(sub(theta, mul(2, ["Arctan", div(T, add(D, s))])), s);
  const logarithm = div(
    logAbs(div(add(add(r2, mul(a, L)), mul(other, T)), D)),
    other,
  );
  const primitive = choose(
    greater(delta),
    atan,
    choose(zeroGuard(delta), div(T, mul(a, D)), logarithm),
  );
  let angular = div(
    sub(add(mul(along, theta), mul(weight, primitive)), mul(across, logAbs(D))),
    r2,
  );
  const power = (v: Formula, k: number): Formula =>
    k === 1 ? v : ["Power", v, k];
  if (order > 1) {
    // M_k is the primitive of D^-k in the angle. At Δ=0, use
    // (T/D^k)' instead of dividing the ordinary recurrence by Δ.
    const moment = (repeated: boolean): Formula => {
      let prev: Formula = theta,
        curr: Formula = repeated
          ? div(T, mul(a, D))
          : choose(greater(delta), atan, logarithm);
      for (let k = 2; k <= order; k++) {
        const next = repeated
          ? div(add(div(T, power(D, k)), mul(k - 1, curr)), mul(2 * k - 1, a))
          : div(
              sub(
                sub(mul(mul(2 * k - 3, a), curr), div(T, power(D, k - 1))),
                mul(k - 2, prev),
              ),
              mul(k - 1, delta),
            );
        prev = curr;
        curr = next;
      }
      return div(
        add(
          add(mul(along, prev), mul(weight, curr)),
          div(across, mul(order - 1, power(D, order - 1))),
        ),
        r2,
      );
    };
    angular = choose(zeroGuard(delta), moment(true), moment(false));
  }
  const constant = div(
    sub(add(mul(p, theta), mul(u, sin)), mul(v, cos)),
    power(a, order),
  );
  // For D = b cos θ + c sin θ, (T/D)′ = (b² + c²)/D².
  // D ≠ 0 already excludes a zero radius on the real domain.
  const centeredSquare =
    order === 2 && !A.terms.length && !U.terms.length && !V.terms.length;
  const angularValue = centeredSquare
    ? div(p === 1 ? T : mul(p, T), mul(r2, D))
    : choose(zeroGuard(r2), constant, angular);
  const moving =
    centeredSquare && slope === 1 ? angularValue : div(angularValue, slope);
  const scaleBranch = (scaled: Formula): Formula =>
    typeof slope === "number"
      ? scaled
      : choose(zeroGuard(slope), mul("x", input), scaled);
  const value = scaleBranch(moving);
  const premises = [
    {
      id: "denominator-nonzero",
      expression: mathExpression(["NotEqual", D, 0]),
    },
  ];
  function assess(candidate: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted real parameter partition or chart formula is unverified.",
      open: ["trigonometric_pole_parameter_cases"],
    };
    if (!eq(candidate, value)) {
      // The full discriminant recurrence is also valid for a centered square.
      if (
        !centeredSquare ||
        !eq(
          candidate,
          scaleBranch(div(choose(zeroGuard(r2), constant, angular), slope)),
        )
      )
        return open;
    }
    const ring = den.ring,
      cosine = ring.generator("poleC"),
      sine = ring.generator("poleS");
    const reconstructed = parallel
      .mul(den)
      .add(residue)
      .add(cross.mul(B.mul(sine).sub(C.mul(cosine))));
    for (let i = 1; i <= order && order > 1; i++) {
      const n = BigInt(i);
      const T = B.mul(sine).sub(C.mul(cosine)),
        L = den.sub(A);
      // D^(i+1) d(T/D^i)/dθ = L D + i T². Reduce by S²+C²=1.
      const lhs = L.mul(den).add(T.pow(2).scale([n, 1n]));
      const rhs = den
        .pow(2)
        .scale([1n - n, 1n])
        .add(A.mul(den).scale([2n * n - 1n, 1n]))
        .sub(disc.scale([n, 1n]));
      if (
        !lhs
          .sub(rhs)
          .quotient(sine.pow(2).add(cosine.pow(2)).sub(ring.constant(1)))
      )
        return open;
    }
    if (!reconstructed.equals(r.mul(num)) || !verifyReciprocalCharts())
      return open;
    return {
      status: "proven",
      used: ["denominator-nonzero"],
      reason:
        "The discriminant selects a smooth arctangent, logarithm or rational primitive on each pole-free component. For zero trigonometric amplitude both coefficients vanish over the reals. The angular derivative recovers the submitted numerator coefficient by coefficient. A zero phase slope integrates a constant.",
      artifact: {
        phase: theta,
        parameters,
        discriminant: delta,
        ...(order > 1
          ? {
              poleOrder: order,
              recurrence:
                "Differentiate T/D^i on each nonzero and repeated discriminant branch",
            }
          : {}),
        radiusSquared: r2,
        angularNumerator: reconstructed.toJSON(),
        charts: [
          "D and D+s have the sign of a for positive discriminant",
          "the conjugate log numerators have product R²D² for negative discriminant",
          "T/(aD) has derivative 1/D at zero discriminant and positive radius",
        ],
        slope,
      },
    };
  }
  return {
    method: "real discriminant cases for a trigonometric pole",
    value: () => value,
    assess,
    premises,
  };
}
export function affineTrigPole(input: Formula, parameters: readonly string[]) {
  if (typeof input !== "object" || input.length !== 3 || input[0] !== "Divide")
    return;
  const denominator = input[2],
    powered =
      typeof denominator === "object" &&
      denominator[0] === "Power" &&
      denominator.length === 3;
  const D = powered ? denominator[1] : denominator,
    k = powered ? denominator[2] : 1;
  if (typeof k !== "number" || !Number.isInteger(k) || k < 1 || k > 12) return;
  const angle = angleOf(D);
  if (angle === undefined) return;
  const slots = [
    "poleD",
    "poleT",
    "poleV",
    "poleAngle",
    "polePrimitive",
    "poleLog",
  ];
  if (
    parameters.some((p) => slots.includes(p) || ["poleS", "poleC"].includes(p))
  )
    return;
  const rawRing = new SparseRing(["poleC", "poleS", ...parameters], "lex"),
    phaseRing = new SparseRing(["x", ...parameters], "lex");
  const atoms = new Map<string, Formula>(
    parameters.map((p) => [JSON.stringify(p), p]),
  );
  const sin: Formula = ["Sin", angle],
    cos: Formula = ["Cos", angle];
  atoms.set(JSON.stringify(sin), "poleS");
  atoms.set(JSON.stringify(cos), "poleC");
  const den = expand(rawRing, renameAtoms(D, atoms)),
    num = expand(rawRing, renameAtoms(input[1], atoms)),
    phase = expand(phaseRing, angle);
  if (
    !phase ||
    phase.terms.some(([e]) => e[0] > 1) ||
    !den ||
    !num ||
    den.terms.some(([e]) => e[0] + e[1] > 1) ||
    num.terms.some(([e]) => e[0] + e[1] > 1)
  )
    return;
  const slope = polynomialFormula(coefficientX(phase, 1));
  if (slope === undefined || slope === 0) return;
  if (den.terms.some(([e]) => e.slice(2).some(Boolean)))
    return k <= 6
      ? symbolicPole(input, D, angle, slope, den, num, parameters, k)
      : undefined;
  const coeff = (i: number, j: number) =>
    den.terms.find(([e]) => e[0] === i && e[1] === j)?.[1] ?? zero;
  const a = coeff(0, 0),
    b = coeff(1, 0),
    c = coeff(0, 1),
    r2 = plus(times(b, b), times(c, c));
  if (!r2[0]) return;
  const delta = plus(times(a, a), neg(r2)),
    positive = delta[0] > 0n;
  const A = numberValue(a),
    L = add(mul(numberValue(b), cos), mul(numberValue(c), sin)),
    T = sub(mul(numberValue(b), sin), mul(numberValue(c), cos));
  const absDelta = positive ? delta : neg(delta),
    root = rationalSquareRoot(absDelta);
  const unsigned: Formula = root
    ? numberValue(root)
    : ["Sqrt", numberValue(absDelta)];
  const s: Formula = positive && a[0] < 0n ? ["Negate", unsigned] : unsigned;
  // These charts do not introduce the seam of tan(angle/2). In the
  // logarithmic case (R²+aL+sT)(R²+aL−sT)=R²D².
  const base: Formula = positive
    ? div(sub(angle, mul(2, ["Arctan", div(T, add(s, D))])), s)
    : delta[0] < 0n
      ? div(logAbs(div(add(add(numberValue(r2), mul(A, L)), mul(s, T)), D)), s)
      : div(T, mul(A, D));
  const ring = new SparseRing([...slots, ...parameters], "lex");
  const [d, t, v, theta, i1, log] = slots.map((s) => ring.generator(s)),
    unit = ring.constant(1);
  const component = (i: number, j: number) =>
    new SparsePolynomial(
      ring,
      num.terms
        .filter(([e]) => e[0] === i && e[1] === j)
        .map(([e, q]) => [[...slots.map(() => 0), ...e.slice(2)], q]),
    );
  const P = component(0, 0),
    pc = component(1, 0),
    ps = component(0, 1);
  const linear = pc.scale(b).add(ps.scale(c)).scale(inv(r2)),
    tangential = ps.scale(b).sub(pc.scale(c)).scale(inv(r2));
  const target = P.add(linear.mul(d.sub(ring.constant(format(a)))))
    .add(tangential.mul(t))
    .mul(v.pow(k));
  const expressions: Formula[] = [D, T, div(1, D), angle, base, logAbs(D)];
  const fields = new Map<string, Formula>(
    parameters.map((p) => [JSON.stringify(p), p]),
  );
  expressions.forEach((f, i) => fields.set(JSON.stringify(f), slots[i]));
  const flat: Formula = ["Equal", slope, 0],
    stationary = mul("x", input);
  const order = k;
  function value(): Formula | undefined {
    const I = [theta, i1];
    for (let n = 2; n <= order; n++) {
      if (delta[0]) {
        I.push(
          I[n - 2]
            .scale([BigInt(2 - n), 1n])
            .add(I[n - 1].scale(times(a, [BigInt(2 * n - 3), 1n])))
            .sub(t.mul(v.pow(n - 1)))
            .scale(inv(times(delta, [BigInt(n - 1), 1n]))),
        );
      } else
        I.push(
          t
            .mul(v.pow(n))
            .add(I[n - 1].scale([BigInt(n - 1), 1n]))
            .scale(inv(times(a, [BigInt(2 * n - 1), 1n]))),
        );
    }
    const odd =
      order === 1
        ? log.scale([-1n, 1n])
        : v.pow(order - 1).scale(rational(1n, BigInt(order - 1)));
    const q = P.sub(linear.scale(a))
      .mul(I[order])
      .add(linear.mul(I[order - 1]))
      .add(tangential.mul(odd));
    const poly = polynomialFormula(q);
    if (poly === undefined) return;
    function render(f: Formula): Formula {
      if (typeof f === "string") return expressions[slots.indexOf(f)] ?? f;
      return typeof f === "number" ? f : [f[0], ...f.slice(1).map(render)];
    }
    const moving = div(render(poly), slope!);
    return typeof slope === "number"
      ? moving
      : ["Which", flat, stationary, "True", moving];
  }
  const premises = positive
    ? []
    : [
        {
          id: "denominator-nonzero",
          expression: mathExpression(["NotEqual", D, 0]),
        },
      ];
  function assess(candidate: Formula): Verdict {
    const open: Verdict = {
      status: "unchecked",
      reason:
        "The submitted pole primitive leaves a branch, domain or reduced derivative unresolved.",
      open: ["trigonometric_pole_derivative"],
    };
    let f = candidate;
    if (typeof slope !== "number") {
      if (
        typeof f !== "object" ||
        f.length !== 5 ||
        f[0] !== "Which" ||
        !eq(f[1], flat) ||
        !eq(f[2], stationary) ||
        f[3] !== "True"
      )
        return open;
      f = f[4];
    }
    if (
      typeof f === "object" &&
      f[0] === "Divide" &&
      f.length === 3 &&
      eq(f[2], slope!)
    )
      f = f[1];
    else if (typeof slope === "number") f = mul(slope, f);
    else return open;
    const q = expand(ring, renameAtoms(f, fields));
    if (!q) return open;
    const minusT = t.scale([-1n, 1n]),
      l = d.sub(ring.constant(format(a)));
    const derivatives = [minusT, l, t.mul(v.pow(2)), unit, v, minusT.mul(v)];
    const residual = derivatives
      .reduce(
        (p, dv, i) => p.add(differentiateAxis(q, i).mul(dv)),
        ring.constant(0),
      )
      .sub(target);
    let power = 0;
    for (const [e] of residual.terms) power = Math.max(power, e[2] - e[0]);
    const cleared = new SparsePolynomial(
      ring,
      residual.terms.map(([e, q]) => [
        [e[0] - e[2] + power, e[1], 0, ...e.slice(3)],
        q,
      ]),
    );
    const quotient = cleared.quotient(
      t
        .pow(2)
        .add(l.pow(2))
        .sub(ring.constant(format(r2))),
    );
    if (!quotient) return open;
    return {
      status: "proven",
      used: premises.map((p) => p.id),
      reason:
        "In the affine angle, D′=−T and T′=D−a. The submitted derivative reduces to the requested fraction by T²+(D−a)²=R². The reciprocal primitive is regular on each original component. The branch at zero phase slope integrates a constant.",
      artifact: {
        phase: angle!,
        slope: slope!,
        constant: format(a),
        radiusSquared: format(r2),
        discriminant: format(delta),
        reciprocalPrimitive: base,
        domain: positive
          ? "|a|>R keeps D and D+s nonzero"
          : delta[0]
            ? "The two conjugate log numerators have product R²D²"
            : "T/(aD) is regular for D≠0",
        clearingPower: power,
        circleQuotient: quotient.toJSON(),
      },
    };
  }
  return {
    method: "reduce a power of an affine trigonometric denominator",
    premises,
    value,
    assess,
  };
}
