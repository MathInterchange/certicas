import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  renameAtoms,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { bareiss } from "./elimination.ts";
import { scalar } from "./local-limits.ts";
import { numberValue, type Formula } from "./logarithmic.ts";
import { translate } from "./normalize-mathjson.mjs";
import { rationalSquareRoot } from "../prototypes/polynomial-factorization/rings.ts";
import {
  format,
  zero,
  plus,
  times,
  rational,
  type Rational,
} from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  f: unknown,
  h: string,
  n: number,
): f is readonly [string, ...Formula[]] =>
  Array.isArray(f) && f[0] === h && f.length === n + 1;
function listMatrix(f: unknown): Formula[][] | undefined {
  if (
    !Array.isArray(f) ||
    f[0] !== "List" ||
    f.length < 2 ||
    f.length > 7 ||
    !f.slice(1).every((row) => node(row, "List", f.length - 1))
  )
    return;
  return f.slice(1).map((row) => row.slice(1));
}
const open = (name: string): Verdict => ({
  status: "unchecked",
  reason:
    "The submitted matrix result leaves an exact polynomial or form obligation open.",
  open: [name],
});
function eigenvalues(rows: Formula[][], domains: Record<string, unknown>) {
  const n = rows.length;
  if (n !== 2 && n !== 3) return;
  const xs = Object.keys(domains);
  if (
    xs.some(
      (x) =>
        !/^[a-z][a-z0-9]*$/.test(x) ||
        !["real", "complex"].includes(String(domains[x])),
    )
  )
    return;
  const R = new SparseRing(["T", "S", ...xs], "lex"),
    T = R.generator("T");
  const atoms = new Map<string, Formula>(xs.map((x) => [JSON.stringify(x), x]));
  const read = (f: Formula) => expand(R, renameAtoms(f, atoms));
  const shift = read(rows[0][0]);
  if (!shift) return;
  const matrix: SparsePolynomial[][] = [];
  let radicand = zero;
  for (let i = 0; i < n; i++) {
    const row = [];
    for (let j = 0; j < n; j++) {
      const p = read(rows[i][j]);
      if (!p) return;
      row.push(p);
      if (i === j) {
        if (!p.equals(shift)) return;
      } else if (Math.abs(i - j) > 1) {
        if (p.terms.length) return;
      } else {
        const c = scalar(rows[i][j]);
        if (!c) return;
        if (i < j) radicand = plus(radicand, times(c, c));
        else if (!p.equals(matrix[j][i])) return;
      }
    }
    matrix.push(row);
  }
  const char = bareiss(
    matrix.map((row, i) =>
      row.map((v, j) => (i === j ? T.sub(v) : v.scale([-1n, 1n]))),
    ),
    R,
  );
  const root = rationalSquareRoot(radicand);
  const v: Formula = root ? numberValue(root) : ["Sqrt", numberValue(radicand)],
    a = polynomialFormula(shift);
  if (a === undefined) return;
  const value = [
    "List",
    ["Subtract", a, v],
    ...(n === 3 ? [a] : []),
    ["Add", a, v],
  ];
  function convert(f: Formula): Formula {
    if (typeof f === "number") return f;
    if (typeof f === "string") return xs.includes(f) ? f : "Unknown";
    if (typeof f !== "object" || !Array.isArray(f)) return "Unknown";
    if (f[0] === "Sqrt" && f.length === 2) {
      const u = scalar(f[1]);
      if (!u || u[0] < 0n) return "Unknown";
      const d = rationalSquareRoot(u);
      if (d) return numberValue(d);
      if (!radicand[0]) return "Unknown";
      const ratio = rationalSquareRoot(
        times(u, rational(radicand[1], radicand[0])),
      );
      return ratio
        ? ["Multiply", numberValue(ratio), root ? numberValue(root) : "S"]
        : "Unknown";
    }
    return [f[0], ...f.slice(1).map(convert)];
  }
  function assess(raw: Formula): Verdict {
    const f = translate(raw);
    if (!node(f, "List", n) && !node(f, "Tuple", n))
      return open("eigenvalue_multiset");
    let product = R.constant(1);
    try {
      for (const term of f.slice(1)) {
        const p = expand(R, convert(term));
        if (!p) return open("exact_real_eigenvalues");
        product = product.mul(T.sub(p));
      }
      const reduced = R.fromTerms(
        product.terms.map(([[k, s, ...v], c]) => [
          [k, s % 2, ...v],
          format(
            times(
              c,
              rational(
                radicand[0] ** BigInt(Math.floor(s / 2)),
                radicand[1] ** BigInt(Math.floor(s / 2)),
              ),
            ),
          ),
        ]),
      );
      if (!reduced.equals(char))
        return open("characteristic_polynomial_and_multiplicities");
    } catch (e) {
      if (e instanceof RangeError) return open("polynomial_budget");
      throw e;
    }
    return {
      status: "proven",
      reason:
        "The product of the linear factors from the submitted multiset expands to the characteristic determinant of the input matrix for every parameter value in the declared domain. Reduction uses the square of the positive radical, and repeated roots retain their multiplicities.",
      artifact: {
        size: n,
        characteristicPolynomial: char.toJSON(),
        radicand: format(radicand),
        completeWithMultiplicities: true,
      },
    };
  }
  return { value, assess, domains };
}
function vandermonde(rows: Formula[][], required: unknown) {
  const n = rows.length;
  if (n < 2 || n > 6) return;
  const count = (n * (n - 1)) / 2;
  if (
    required !== undefined &&
    required !== count + " factors over the rationals" &&
    !(count === 10 && required === "ten factors over the rationals")
  )
    return;
  const xs = rows.map((row) => row[1]);
  if (
    !xs.every(
      (v): v is string => typeof v === "string" && /^[a-z][a-z0-9]*$/.test(v),
    ) ||
    new Set(xs).size !== n
  )
    return;
  const R = new SparseRing(xs, "lex"),
    X = xs.map((x) => R.generator(x));
  const matrix = rows.map((row, i) =>
    row.map((f, j) => {
      const expected = X[i].pow(j);
      return expand(R, f)?.equals(expected) ? expected : undefined;
    }),
  );
  if (!matrix.every((row) => row.every((p) => p !== undefined))) return;
  const det = bareiss(matrix as SparsePolynomial[][], R);
  const factors: Formula[] = [];
  for (let j = 1; j < n; j++)
    for (let i = 0; i < j; i++)
      factors.push(["Tuple", ["Subtract", xs[j], xs[i]], 1]);
  const value = ["Tuple", 1, ["List", ...factors]];
  function assess(raw: Formula): Verdict {
    const f = translate(raw);
    if (!node(f, "Tuple", 2) || !node(f[2], "List", count))
      return open("unit_and_linear_factors");
    const unit = scalar(f[1]);
    if (!unit || unit[0] === 0n) return open("nonzero_rational_unit");
    let product = R.constant(format(unit));
    for (const item of f[2].slice(1)) {
      if (!node(item, "Tuple", 2) || item[2] !== 1)
        return open("multiplicity_one_factors");
      const p = expand(R, item[1]);
      if (
        !p ||
        !p.terms.some(([v]) => v.some((k) => k !== 0)) ||
        p.terms.some(([v]) => v.reduce((a, b) => a + b, 0) > 1)
      )
        return open("nonconstant_linear_factors");
      product = product.mul(p);
    }
    if (!product.equals(det)) return open("determinant_reconstruction");
    return {
      status: "proven",
      reason:
        "Fraction-free elimination computes the determinant of the exact input matrix. The submitted unit times all factors reconstructs that polynomial. Each nonconstant rational linear factor is irreducible.",
      artifact: {
        variables: xs,
        linearFactors: count,
        unit: format(unit),
        expandedTerms: det.terms.length,
      },
    };
  }
  return {
    value,
    assess,
    domains: Object.fromEntries(xs.map((x) => [x, "complex"])),
  };
}
export function structuredMatrix(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises", "requiredForm"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command),
    d = source.domains === undefined ? {} : source.domains;
  if (d === null || typeof d !== "object" || Array.isArray(d)) return;
  if (node(cmd, "Eigenvalues", 1) && source.requiredForm === undefined) {
    const rows = listMatrix(cmd[1]);
    if (rows) {
      // Unconstrained symbolic polynomial entries are indeterminates over C.
      const coeffs: Record<string, unknown> = { ...d };
      function names(f: Formula) {
        if (
          typeof f === "string" &&
          /^[a-z][a-z0-9]*$/.test(f) &&
          !(f in coeffs)
        )
          coeffs[f] = "complex";
        if (typeof f === "object") f.slice(1).forEach(names);
      }
      if (source.domains === undefined) rows.flat().forEach(names);
      return eigenvalues(rows, coeffs);
    }
  }
  if (
    node(cmd, "Factor", 1) &&
    node(cmd[1], "Determinant", 1) &&
    !Object.keys(d).length
  ) {
    const rows = listMatrix(cmd[1][1]);
    if (rows) return vandermonde(rows, source.requiredForm);
  }
}

// For J = [[0,1],[-1,0]], J² = −I. Grouping the absolutely convergent
// exponential series by parity computes exp(aI + bJ) for all real a,b.
export function planarExponential(source: Record<string, unknown>) {
  if (
    source.command !== null ||
    Object.keys(source).some(
      (k) => !["command", "recipe", "unsupported"].includes(k),
    )
  )
    return;
  const recipe = source.recipe as Record<string, unknown> | undefined;
  if (
    !recipe ||
    recipe.kind !== "matrix_exponential" ||
    Object.keys(recipe).some((k) => !["kind", "variable", "matrix"].includes(k))
  )
    return;
  const x = recipe.variable,
    m = recipe.matrix;
  if (
    typeof x !== "string" ||
    !/^[a-z][a-z0-9]*$/.test(x) ||
    !Array.isArray(m) ||
    m.length !== 2 ||
    !m.every((r) => Array.isArray(r) && r.length === 2)
  )
    return;
  const ring = new SparseRing([x], "lex");
  const read = (f: Formula) => expand(ring, translate(f));
  const a = read(m[0][0]),
    b = read(m[0][1]);
  if (
    !a ||
    !b ||
    !read(m[1][1])?.equals(a) ||
    !read(m[1][0])?.equals(b.scale([-1n, 1n]))
  )
    return;
  const diagonal = polynomialFormula(a),
    angle = polynomialFormula(b);
  if (diagonal === undefined || angle === undefined) return;
  const scaled = (v: Formula): Formula =>
    diagonal === 0 || v === 0 ? v : ["Multiply", ["Exp", diagonal], v];
  const c = scaled(angle === 0 ? 1 : ["Cos", angle]),
    s = scaled(angle === 0 ? 0 : ["Sin", angle]);
  const value = [
    "List",
    ["List", c, s],
    ["List", s === 0 ? 0 : ["Negate", s], c],
  ];
  const R = new SparseRing(["E", "C", "S", x], "lex");
  const eAtom = a.terms.length ? "E" : 1,
    cAtom = b.terms.length ? "C" : 1,
    sAtom = b.terms.length ? "S" : 0;
  const cosEntry = expand(R, eAtom)!.mul(expand(R, cAtom)!);
  const sinEntry = expand(R, eAtom)!.mul(expand(R, sAtom)!);
  const expected = [
    [cosEntry, sinEntry],
    [sinEntry.scale([-1n, 1n]), cosEntry],
  ];
  const negAngle = b.scale([-1n, 1n]);
  function convert(f: Formula): Formula {
    if (typeof f === "number" || f === x) return f;
    if (f === "ExponentialE")
      return a!.equals(ring.constant(1)) ? "E" : "Unknown";
    if (typeof f !== "object" || !Array.isArray(f)) return "Unknown";
    if (["Exp", "Cos", "Sin"].includes(f[0]) && f.length === 2) {
      const phase = read(f[1]);
      if (!phase) return "Unknown";
      if (!phase.terms.length) return f[0] === "Sin" ? 0 : 1;
      if (f[0] === "Exp") return phase.equals(a!) ? eAtom : "Unknown";
      if (phase.equals(b!)) return f[0] === "Cos" ? cAtom : sAtom;
      if (phase.equals(negAngle))
        return f[0] === "Cos" ? cAtom : ["Negate", sAtom];
      return "Unknown";
    }
    return [f[0], ...f.slice(1).map(convert)];
  }
  function assess(raw: Formula): Verdict {
    const rows = listMatrix(translate(raw));
    if (rows?.length !== 2) return open("planar_exponential_shape");
    for (let i = 0; i < 2; i++)
      for (let j = 0; j < 2; j++)
        if (!expand(R, convert(rows[i][j]))?.equals(expected[i][j]))
          return open("planar_exponential_entries");
    return {
      status: "proven",
      reason:
        "The input is aI+bJ with J²=−I. Its commuting scalar part contributes exp(a), and the even and odd series of exp(bJ) give cos(b)I+sin(b)J. Each submitted entry agrees identically for every real parameter.",
      artifact: {
        diagonal,
        angle,
        generator: [
          [0, 1],
          [-1, 0],
        ],
      },
    };
  }
  return { value, assess, domains: { [x]: "real" } };
}
