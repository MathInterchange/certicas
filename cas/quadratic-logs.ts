// Real embeddings of Q(sqrt(discriminant)). The generator denotes the positive root.
import {
  rationalSquareRoot,
  type Scalar,
} from "../prototypes/polynomial-factorization/rings.ts";
import {
  format,
  plus,
  times,
  zero,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import { polynomial, type Formula } from "./logarithmic.ts";
import { realRadical } from "./real-radical.ts";
import type { Verdict } from "./trace.ts";

export function quadraticLogs(input: Formula) {
  if (typeof input !== "object" || input[0] !== "Divide" || input.length !== 3)
    return;
  const numerator = polynomial(input[1]),
    denominator = polynomial(input[2]);
  if (!numerator || numerator.length > 2 || denominator?.length !== 3) return;
  const [c, b, a] = denominator,
    delta = plus(times(b, b), times([-4n, 1n], times(a, c)));
  if (delta[0] <= 0n || rationalSquareRoot(delta)) return;
  const radical = realRadical(delta);
  if (!radical) return;
  const { field, s, coeff, expression, constant, affine } = radical;
  const A = coeff(a),
    B = coeff(b),
    C = coeff(c);
  const N0 = coeff(numerator[0]),
    N1 = coeff(numerator[1] ?? zero);
  const roots = [s.neg(), s].map((v) => v.sub(B).div(A.mul(2)));
  if (a[0] < 0n) roots.reverse();
  const bounds = roots.map(expression);
  if (bounds[0] === undefined || bounds[1] === undefined) return;
  function value(): Formula | undefined {
    const terms: Formula[] = [];
    for (const [i, r] of roots.entries()) {
      // Res(P/D,r) = P(r)/D'(r). For a nonzero real t, (log(t²)/2)' = t'/t.
      const scale = expression(
        N0.add(N1.mul(r)).div(A.mul(2).mul(r).add(B)).div(2),
      );
      if (scale === undefined) return;
      const diff: Formula = ["Subtract", "x", bounds[i]!];
      terms.push(["Multiply", scale, ["Ln", ["Power", diff, 2]]]);
    }
    return ["Add", terms[0], terms[1]];
  }
  // Read exact constants in the declared real embedding, including equivalent radicals.
  function assess(candidate: Formula): Verdict {
    const intervals = bounds.concat([undefined]).map((upper, i) => ({
      lower: i ? bounds[i - 1] : "-infinity",
      upper: upper ?? "+infinity",
      open: true,
      constant: "C" + (i + 1),
    }));
    // Compare D times the differentiated candidate with P in the number field.
    let n0 = field.element(0),
      n1 = field.element(0);
    const guards: Formula[] = [];
    function visit(f: Formula, k: Scalar): boolean {
      if (constant(f)) return true;
      if (typeof f !== "object") return false;
      const [op, l, r] = f;
      if (f.length === 3 && (op === "Add" || op === "Subtract"))
        return visit(l, k) && visit(r, op === "Add" ? k : k.neg());
      if (op === "Multiply" && f.length === 3) {
        const u = constant(l),
          v = constant(r);
        return u ? visit(r, k.mul(u)) : v ? visit(l, k.mul(v)) : false;
      }
      if (op !== "Ln" || f.length !== 2 || typeof l !== "object") return false;
      const abs = l[0] === "Abs" && l.length === 2,
        squared = l[0] === "Power" && l.length === 3 && l[2] === 2;
      if (!abs && !squared) return false;
      const arg = l[1],
        linear = affine(arg),
        weight = squared ? k.mul(2) : k;
      if (linear && !linear[1].equals(0)) {
        const root = linear[0].neg().div(linear[1]);
        const i = roots.findIndex((r) => r.equals(root));
        if (i < 0) return false;
        const m = weight.mul(A);
        n1 = n1.add(m);
        n0 = n0.sub(m.mul(roots[1 - i]));
      } else {
        // log|k D| contributes D'/D for any nonzero rational k.
        const p = polynomial(arg);
        if (p?.length !== 3) return false;
        const factor = coeff(p[2]).div(A);
        if (
          !coeff(p[1]).equals(B.mul(factor)) ||
          !coeff(p[0]).equals(C.mul(factor))
        )
          return false;
        n1 = n1.add(weight.mul(A).mul(2));
        n0 = n0.add(weight.mul(B));
      }
      guards.push(l);
      return true;
    }
    if (!visit(candidate, field.element(1)))
      return {
        status: "unchecked",
        reason:
          "Could not discharge the real logarithm or derivative obligations in this quadratic field",
        open: ["definedness_and_derivative"],
      };
    if (!n0.equals(N0) || !n1.equals(N1)) {
      // Both poles are irrational. A nonzero affine residual cannot vanish at both 0 and 1.
      const x = n0.equals(N0) ? 1 : 0;
      return {
        status: "refuted",
        reason:
          "The cleared derivative and integrand differ at this rational point",
        point: { x: { numerator: String(x), denominator: "1" } },
        artifact: {
          derivative: [n0.toJSON(), n1.toJSON()],
          expected: [N0.toJSON(), N1.toJSON()],
          discriminant: format(delta),
        },
      };
    }
    return {
      status: "proven",
      used: ["denominator-nonzero"],
      reason:
        "All logarithm arguments are positive on each open interval. Clearing the denominator gives the input numerator by exact arithmetic in the positive real embedding.",
      artifact: {
        discriminant: format(delta),
        intervals,
        positiveLogArguments: guards,
        clearedDerivative: [n0.toJSON(), n1.toJSON()],
      },
    };
  }
  return { value, assess, denominator: input[2] };
}
