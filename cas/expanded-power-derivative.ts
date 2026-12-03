import { SparseRing, SparsePolynomial } from "./sparse.ts";
import type { Verdict } from "./trace.ts";
import type { Formula } from "./logarithmic.ts";

const A: Formula = ["Power", "x", "y"],
  B: Formula = ["Power", "y", "z"],
  C: Formula = ["Power", "z", "x"];
export const basePowerDerivative: Formula = [
  "Which",
  ["Equal", "x", 0],
  ["Which", ["Equal", "y", 1], 1, "True", 0],
  "True",
  ["Divide", ["Multiply", "y", A], "x"],
];
export const exponentPowerDerivative: Formula = [
  "Which",
  ["Equal", "z", 0],
  0,
  "True",
  ["Multiply", ["Ln", "z"], C],
];
const same = (a: unknown, b: unknown) =>
  JSON.stringify(a) === JSON.stringify(b);

export function checkExpandedPowerDerivative(
  expression: unknown,
  variable: unknown,
  candidate: unknown,
): Verdict {
  const open: Verdict = {
    status: "unchecked",
    reason:
      "The expanded derivative requires defined power rules and a coefficient identity on its real differentiability domain.",
    open: ["differentiate_with_real_power_definedness"],
  };
  if (
    !Array.isArray(expression) ||
    expression[0] !== "Power" ||
    expression.length !== 3 ||
    !same(expression[1], ["Add", A, B, C]) ||
    variable !== "x"
  )
    return open;
  const n = expression[2];
  if (!Number.isSafeInteger(n) || n < 1 || n > 50) return open;
  const R = new SparseRing(["A", "B", "C", "dA", "dC"], "lex");
  const atoms = new Map(
    [A, B, C, basePowerDerivative, exponentPowerDerivative].map((v, i) => [
      JSON.stringify(v),
      R.generator(R.variables[i]),
    ]),
  );
  function read(f: unknown): SparsePolynomial | undefined {
    if (typeof f === "number" && Number.isSafeInteger(f)) return R.constant(f);
    if (
      f &&
      typeof f === "object" &&
      Object.keys(f).length === 1 &&
      "num" in f &&
      typeof f.num === "string" &&
      /^-?\d{1,40}$/.test(f.num)
    )
      return R.constant(f.num);
    if (!Array.isArray(f)) return;
    if (f[0] === "Which" || (f[0] === "Power" && typeof f[1] === "string"))
      return atoms.get(JSON.stringify(f));
    if (
      f[0] === "Power" &&
      f.length === 3 &&
      Number.isInteger(f[2]) &&
      f[2] >= 1 &&
      f[2] <= 50
    )
      return read(f[1])?.pow(f[2]);
    if ((f[0] === "Multiply" || f[0] === "Add") && f.length >= 3) {
      const parts: SparsePolynomial[] = [];
      for (const child of f.slice(1)) {
        const p = read(child);
        if (!p) return;
        parts.push(p);
      }
      return f[0] === "Multiply"
        ? parts.reduce((a, b) => a.mul(b))
        : new SparsePolynomial(
            R,
            parts.flatMap((p) => p.terms),
          );
    }
  }
  try {
    const actual = read(candidate);
    if (!actual) return open;
    // Compare against n(A+B+C)^(n−1)(dA+dC), independently of the
    // producer's termwise product rule. Each exact multinomial satisfies
    // M(i+1,j,k-1)/M(i,j,k)=k/(i+1), likewise for the j-index.
    const expected: [number[], readonly [bigint, bigint]][] = [];
    let row = BigInt(n);
    for (let i = 0; i < n; i++) {
      let c = row;
      for (let j = 0; j < n - i; j++) {
        const k = n - 1 - i - j;
        expected.push(
          [
            [i, j, k, 1, 0],
            [c, 1n],
          ],
          [
            [i, j, k, 0, 1],
            [c, 1n],
          ],
        );
        c = (c * BigInt(k)) / BigInt(j + 1);
      }
      row = (row * BigInt(n - 1 - i)) / BigInt(i + 1);
    }
    if (!actual.equals(new SparsePolynomial(R, expected))) return open;
    return {
      status: "proven",
      reason:
        "The submitted coefficients equal n(A+B+C)^(n−1)(A′+C′). The power rules handle zero bases explicitly on the open real differentiability domain with y and z fixed.",
      artifact: {
        degree: n,
        coefficientCount: expected.length,
        baseDerivative: basePowerDerivative,
        exponentDerivative: exponentPowerDerivative,
        domainArguments: [
          "For nonzero x on a real branch, d(x^y)/dx=y*x^y/x. At x=0 a differentiable real power has derivative 1 for y=1 and 0 otherwise. For 0<y<1 and z>0 the outer base at zero is positive, so taking the outer power cannot remove the derivative singularity.",
          "For z>0 use log(z)*z^x. At z=0 its real interior domain is x>0 and it is identically zero. Negative z has no open real interval in the exponent. The factor y^z is constant wherever defined.",
        ],
      },
    };
  } catch (e) {
    if (e instanceof RangeError) return open;
    throw e;
  }
}
