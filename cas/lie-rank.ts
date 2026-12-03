import {
  read,
  derivative,
  Unsupported,
} from "../prototypes/guided-integration/expressions.ts";
import { SparseRing, type SparsePolynomial } from "./sparse.ts";
import {
  expand,
  renameAtoms,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { type Formula } from "./logarithmic.ts";
import { scalar } from "./local-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import { format } from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Verdict } from "./trace.ts";
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
export function lieRank(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "problem", "domains", "premises"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const problem = source.problem as Record<string, unknown> | undefined,
    cmd = translate(source.command);
  if (
    !problem ||
    problem.operation !== "lie_algebra_rank" ||
    Object.keys(problem).some(
      (k) => !["operation", "coordinates", "vectorFields"].includes(k),
    ) ||
    !node(cmd, "MatrixRank", 1) ||
    !node(cmd[1], "List", 3)
  )
    return;
  const coordinates = problem.coordinates,
    fs = problem.vectorFields;
  if (
    !Array.isArray(coordinates) ||
    coordinates.length !== 3 ||
    new Set(coordinates).size !== 3 ||
    !coordinates.every(
      (x) => typeof x === "string" && /^[a-z][a-z0-9]*$/.test(x),
    ) ||
    !Array.isArray(fs) ||
    fs.length !== 2 ||
    !fs.every((f) => Array.isArray(f) && f.length === 3)
  )
    return;
  const xs: string[] = coordinates;
  const vectors: unknown[][] = fs;
  const domains = source.domains;
  if (
    domains !== undefined &&
    (!domains ||
      typeof domains !== "object" ||
      Array.isArray(domains) ||
      Object.entries(domains).some(([k, v]) => !xs.includes(k) || v !== "real"))
  )
    return;
  const names = xs.flatMap((x, i) => [x, "Sin" + i, "Cos" + i]);
  const R = new SparseRing(names, "lex"),
    atoms = new Map<string, Formula>(),
    restore = new Map<string, Formula>();
  for (const [i, x] of xs.entries()) {
    for (const [f, v] of [
      [x, x],
      [["Sin", x], "Sin" + i],
      [["Cos", x], "Cos" + i],
    ] as const) {
      atoms.set(JSON.stringify(f), v);
      restore.set(JSON.stringify(v), f);
    }
  }
  const poly = (f: Formula) => expand(R, renameAtoms(f, atoms));
  function polynomial(f: Formula) {
    const p = poly(f);
    if (!p)
      throw new Unsupported(
        "Polynomial degree or domain outside the rank checker",
      );
    return p;
  }
  function differentiated(f: Formula): Formula {
    if (typeof f !== "object" || !Array.isArray(f)) return f;
    if (f[0] === "D") {
      if (
        !node(f, "D", 2) ||
        typeof f[2] !== "string" ||
        !xs.includes(f[2]) ||
        !poly(f[1])
      )
        throw new Unsupported("Undeclared derivative or open domain");
      return derivative(read(f[1], xs), f[2]);
    }
    return [f[0], ...f.slice(1).map(differentiated)];
  }
  function reduce(p: SparsePolynomial) {
    let result = R.constant(0);
    for (const [powers, c] of p.terms) {
      let term = R.constant(format(c));
      for (let i = 0; i < 3; i++) {
        const k = powers[3 * i + 2],
          s = R.generator(names[3 * i + 1]);
        term = term
          .mul(R.generator(xs[i]).pow(powers[3 * i]))
          .mul(s.pow(powers[3 * i + 1]));
        if (k >= 2)
          term = term.mul(
            R.constant(1)
              .sub(s.pow(2))
              .pow(Math.floor(k / 2)),
          );
        if (k % 2) term = term.mul(R.generator(names[3 * i + 2]));
      }
      result = result.add(term);
    }
    return result;
  }
  try {
    const fields = vectors.map((row) =>
      row.map((expr) => {
        const f = translate(expr);
        if (!poly(f))
          throw new Unsupported("Field outside the smooth polynomial fragment");
        return read(f, xs);
      }),
    );
    const [f, g] = fields,
      bracket = f.map((_, i) =>
        xs.reduce(
          (p, x, j) =>
            p
              .add(polynomial(derivative(g[i], x)).mul(poly(f[j])!))
              .sub(polynomial(derivative(f[i], x)).mul(poly(g[j])!)),
          R.constant(0),
        ),
      );
    const rows = f.map((_, i) => [poly(f[i])!, poly(g[i])!, bracket[i]]);
    for (const [i, row] of cmd[1].slice(1).entries()) {
      if (!node(row, "List", 3)) return;
      for (let j = 0; j < 3; j++) {
        const item = poly(differentiated(row[j + 1]));
        if (!item || reduce(item.sub(rows[i][j])).terms.length) return;
      }
    }
    const [a, b, c] = rows;
    const minor = (i: number, j: number) => b[i].mul(c[j]).sub(b[j].mul(c[i]));
    const det = reduce(
      a[0]
        .mul(minor(1, 2))
        .sub(a[1].mul(minor(0, 2)))
        .add(a[2].mul(minor(0, 1))),
    );
    if (det.terms.length !== 1 || det.terms[0][0].some((n) => n !== 0)) return;
    const bracketValue = bracket
      .map((p) => polynomialFormula(p))
      .map((p) => (p !== undefined ? renameAtoms(p, restore) : undefined));
    if (bracketValue.some((p) => p === undefined)) return;
    function assess(raw: Formula): Verdict {
      const v = scalar(translate(raw));
      if (!v || format(v) !== "3")
        return {
          status: "unchecked",
          reason:
            "The submitted rank differs from the dimension certified by the global minor.",
          open: ["lie_algebra_rank"],
        };
      return {
        status: "proven",
        reason:
          "The columns are the two input fields and their Lie bracket Dg·f−Df·g. Their determinant reduces to a nonzero real constant using sin²+cos²=1. The columns span the full three-dimensional tangent space at every state.",
        artifact: {
          bracket: bracketValue,
          determinant: format(det.terms[0][1]),
          coordinates: xs,
          rank: 3,
        },
      };
    }
    return {
      value: 3,
      assess,
      domains: Object.fromEntries(xs.map((x) => [x, "real"])),
    };
  } catch (e) {
    if (e instanceof RangeError || e instanceof Unsupported) return;
    throw e;
  }
}
