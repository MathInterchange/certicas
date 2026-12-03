import { SparsePolynomial, SparseRing } from "./sparse.ts";
import {
  expand,
  renameAtoms,
  polynomialFormula,
  coefficientX,
} from "./polynomial-primitive.ts";
import {
  rational,
  times,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";
import { translate } from "./normalize-mathjson.mjs";

export function sineCosineTaylor(
  input: Formula,
  variable: string,
  center: number,
  order: number,
) {
  if (
    center !== 0 ||
    !Number.isInteger(order) ||
    order < 0 ||
    order > 15 ||
    !/^[a-z][a-z0-9]*$/.test(variable)
  )
    return;
  if (typeof input !== "object" || input[0] !== "Sin" || input.length !== 2)
    return;
  const inner = input[1];
  if (typeof inner !== "object" || inner[0] !== "Cos" || inner.length !== 2)
    return;
  const phase = inner[1];
  if (
    typeof phase !== "object" ||
    phase[0] !== "Add" ||
    phase.length !== 3 ||
    phase[2] !== variable ||
    typeof phase[1] !== "number" ||
    !Number.isSafeInteger(phase[1])
  )
    return;
  const offset = phase[1],
    ring = new SparseRing([variable, "C", "S", "U", "V"], "lex");
  const [X, C, S, U, V] = ring.variables.map((v) => ring.generator(v));
  const cos: Formula = ["Cos", offset],
    sin: Formula = ["Sin", offset];
  const constants: Formula[] = [variable, cos, sin, ["Sin", cos], ["Cos", cos]];
  const atoms = new Map(
    constants.map((f, i) => [JSON.stringify(f), ring.variables[i]]),
  );
  function restore(f: Formula): Formula {
    if (typeof f === "string") return constants[ring.variables.indexOf(f)];
    return typeof f === "number" ? f : [f[0], ...f.slice(1).map(restore)];
  }
  // Formal composition via u'=c'v, v'=-c'u and c''=-c.
  function value(): Formula {
    const c = [C, S.scale([-1n, 1n])],
      u = [U],
      v = [V];
    let polynomial = U;
    for (let n = 1; n <= order; n++) {
      if (n >= 2) c.push(c[n - 2].scale(rational(-1n, BigInt(n * (n - 1)))));
      let sn = ring.constant(0),
        cn = ring.constant(0);
      for (let j = 1; j <= n; j++) {
        const d = c[j].scale(rational(BigInt(j), BigInt(n)));
        sn = sn.add(d.mul(v[n - j]));
        cn = cn.sub(d.mul(u[n - j]));
      }
      u.push(sn);
      v.push(cn);
      polynomial = polynomial.add(sn.mul(X.pow(n)));
    }
    const f = polynomialFormula(polynomial);
    if (f === undefined)
      throw RangeError("Taylor coefficient encoding exceeded");
    return restore(f);
  }
  // Independently differentiate polynomials in the four functions before
  // evaluating at the center. Dividing by k+1 advances from f^(k)/k!.
  const rates = [
    ring.constant(0),
    S.scale([-1n, 1n]),
    C,
    S.mul(V).scale([-1n, 1n]),
    S.mul(U),
  ];
  function next(p: SparsePolynomial, k: number) {
    let result = ring.constant(0);
    for (let i = 1; i < rates.length; i++) {
      const partial = new SparsePolynomial(
        ring,
        p.terms
          .filter(([v]) => v[i] > 0)
          .map(([v, c]) => [
            v.map((d, j) => d - Number(i === j)),
            times(c, rational(BigInt(v[i]), BigInt(k))),
          ]),
      );
      result = result.add(partial.mul(rates[i]));
    }
    return result;
  }
  function assess(candidate: Formula): Verdict {
    const p = expand(ring, renameAtoms(translate(candidate), atoms));
    let coefficient = U;
    if (p && p.terms.every(([v]) => v[0] <= order)) {
      for (let k = 0; k <= order; k++) {
        if (!coefficientX(p, k).equals(coefficient)) break;
        if (k === order)
          return {
            status: "proven",
            reason:
              "Every submitted coefficient is the exact derivative at the center divided by its factorial. Sine and cosine are entire, so their composition has a Taylor remainder of the stated order.",
            artifact: {
              center,
              order,
              coefficientsChecked: order + 1,
              remainderOrder: order + 1,
            },
          };
        coefficient = next(coefficient, k + 1);
      }
    }
    return {
      status: "unchecked",
      reason:
        "The submitted polynomial has an unresolved Taylor coefficient or degree.",
      open: ["taylor_coefficients_and_remainder"],
    };
  }
  return { value, assess };
}
