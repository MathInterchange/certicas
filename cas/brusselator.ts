import { SparseRing, nonzeroPoint } from "./sparse.ts";
import {
  expand,
  differentiateX,
  polynomialFormula,
} from "./polynomial-primitive.ts";
import { rational } from "../prototypes/polynomial-factorization/polynomial.ts";
import type { Formula } from "./logarithmic.ts";
import type { Verdict } from "./trace.ts";

const rhsText = [
  "1+u_i^2*v_i-4*u_i+(u_next-2*u_i+u_previous)",
  "3*u_i-u_i^2*v_i+(v_next-2*v_i+v_previous)",
];
const pointText = ["u_i=0.1*i+0.001*k", "v_i=0.2*i+0.002*k"];
const sameList = (a: unknown, b: readonly unknown[]) =>
  Array.isArray(a) && a.length === b.length && a.every((t, i) => t === b[i]);
const validSize = (n: number) => Number.isInteger(n) && n >= 3 && n <= 128;
export function brusselator(cells: number) {
  if (!validSize(cells)) throw RangeError("Expected 3–128 periodic cells");
  const variable = (species: string, i: number) =>
    species + (((i + cells) % cells) + 1);
  const equations: Formula[] = [],
    variables: string[] = [];
  for (let i = 0; i < cells; i++) {
    const u = variable("u", i),
      v = variable("v", i);
    const reaction: Formula = ["Multiply", ["Power", u, 2], v];
    const diffusion = (species: string, current: string): Formula => [
      "Add",
      variable(species, i + 1),
      ["Multiply", -2, current],
      variable(species, i - 1),
    ];
    equations.push(
      ["Add", 1, reaction, ["Multiply", -4, u], diffusion("u", u)],
      ["Add", ["Multiply", 3, u], ["Negate", reaction], diffusion("v", v)],
    );
    variables.push(u, v);
  }
  return { equations, variables };
}
export function coordinateValues(cells: number, k: number) {
  const state: Record<string, number> = {};
  for (let i = 1; i <= cells; i++) {
    state["u" + i] = 0.1 * i + 0.001 * k;
    state["v" + i] = 0.2 * i + 0.002 * k;
  }
  return state;
}

function normalize(f: unknown): Formula | undefined {
  if (typeof f === "number" || typeof f === "string") return f;
  if (!Array.isArray(f) || typeof f[0] !== "string") return;
  const [h, ...rest] = f,
    args: Formula[] = [];
  for (const operand of rest) {
    const a = normalize(operand);
    if (a === undefined) return;
    args.push(a);
  }
  if (h === "Square" && args.length === 1) return ["Power", args[0], 2];
  if (h === "Rational" && args.length === 2)
    return ["Divide", args[0], args[1]];
  if ((h === "Add" || h === "Multiply") && args.length >= 2)
    return args.slice(1).reduce<Formula>((a, b) => [h, a, b], args[0]);
  return [h, ...args];
}
function symbols(f: Formula, into = new Set<string>()) {
  if (typeof f === "string") into.add(f);
  if (Array.isArray(f)) for (const a of f.slice(1)) symbols(a, into);
  return into;
}

type SymbolicEntry = [number, number, Formula];
type Term = { scale: number; axes: number[] };
type Entry = { row: number; column: number; terms: Term[] };

// Expand each local equation over Q, differentiate its monomials in each
// variable present, and compile the nonzero entries into sparse products.
export function compileBrusselator(cells: number) {
  const { variables, equations } = brusselator(cells);
  const entries: Entry[] = [],
    symbolicEntries: SymbolicEntry[] = [];
  for (const [row, rhs] of equations.entries()) {
    const f = normalize(rhs)!,
      local = [...symbols(f)].sort(
        (a, b) => variables.indexOf(a) - variables.indexOf(b),
      );
    for (const v of local) {
      const ring = new SparseRing([v, ...local.filter((w) => w !== v)], "lex");
      const diff = differentiateX(expand(ring, f)!);
      if (!diff.terms.length) continue;
      const column = variables.indexOf(v);
      symbolicEntries.push([row, column, polynomialFormula(diff)!]);
      const terms = diff.terms.map(([powers, [n, d]]) => {
        const axes = powers.flatMap((p, i) =>
          Array<number>(p).fill(variables.indexOf(ring.variables[i])),
        );
        if (d !== 1n || axes.length > 2 || !Number.isSafeInteger(Number(n)))
          throw RangeError(
            "Unexpected derivative outside quadratic integer stencil",
          );
        return { scale: Number(n), axes };
      });
      entries.push({ row, column, terms });
    }
  }
  const evaluate = (state: readonly number[]) => {
    if (state.length !== variables.length || !state.every(Number.isFinite))
      throw RangeError("Invalid Brusselator state");
    return entries.map(({ row, column, terms }) => [
      row,
      column,
      terms.reduce(
        (sum, { scale, axes }) =>
          sum + axes.reduce((term, axis) => term * state[axis], scale),
        0,
      ),
    ]);
  };
  // Coordinates are integer thousandths. Terms are at most quadratic, so
  // each matrix entry scales exactly to an integer in millionths.
  const evaluateMillionths = (k: number) => {
    const state = variables.map(
      (_, j) => (1 + (j % 2)) * (100 * (1 + Math.floor(j / 2)) + k),
    );
    return entries.map(({ terms }) =>
      terms.reduce(
        (sum, { scale, axes }) =>
          sum +
          axes.reduce(
            (term, axis) => term * state[axis],
            scale * 1000 ** (2 - axes.length),
          ),
        0,
      ),
    );
  };
  const diagonal = entries.flatMap(({ row, column }, i) =>
    row === column ? [i] : [],
  );
  const traceSum = () => {
    let total = 0n;
    for (let k = 1; k <= 1000; k++) {
      const values = evaluateMillionths(k);
      // With N<=128, each integer partial sum is below 2^53. Accumulate the
      // 1000 trace totals as BigInt before division by the common scale.
      total += BigInt(diagonal.reduce((s, j) => s + values[j], 0));
    }
    const [n, d] = rational(total, 1000000n);
    return ["Rational", Number(n), Number(d)] as const;
  };
  return { variables, symbolicEntries, evaluate, traceSum };
}

const pending = (reason: string): Verdict => ({
  status: "unchecked",
  reason,
  open: ["verify_brusselator_result"],
});
const object = (v: unknown): v is Record<string, unknown> =>
  !!v && typeof v === "object" && !Array.isArray(v);
const idx = (v: unknown, size: number): v is number =>
  typeof v === "number" && Number.isInteger(v) && v >= 0 && v < size;

function checkJacobian(cells: number, raw: unknown): Verdict {
  const size = cells * 2,
    { variables } = brusselator(cells);
  if (
    !object(raw) ||
    raw.kind !== "compiled_jacobian_sample" ||
    !sameList(raw.shape, [size, size]) ||
    !sameList(raw.variables, variables) ||
    !Array.isArray(raw.symbolicEntries) ||
    !Array.isArray(raw.entries) ||
    raw.pointIndex !== 7
  )
    return pending(
      "Expected the symbolic sparse matrix, state order, shape and build-point evaluation.",
    );
  const expected = new Map<number, Formula>(),
    pointValues = new Map<number, number>();
  // Product rule for u^2 v, plus the independent periodic Laplacian stencil.
  const sample = coordinateValues(cells, 7);
  for (let i = 0; i < cells; i++) {
    const r = 2 * i,
      u = variables[r],
      v = variables[r + 1],
      mixed: Formula = ["Multiply", ["Multiply", 2, u], v],
      square: Formula = ["Power", u, 2];
    const set = (row: number, col: number, f: Formula, num: number) => {
      expected.set(row * size + col, f);
      pointValues.set(row * size + col, num);
    };
    set(r, r, ["Subtract", mixed, 6], 2 * sample[u] * sample[v] - 6);
    set(r, r + 1, square, sample[u] ** 2);
    set(r + 1, r, ["Subtract", 3, mixed], 3 - 2 * sample[u] * sample[v]);
    set(
      r + 1,
      r + 1,
      ["Subtract", ["Negate", square], 2],
      -(sample[u] ** 2) - 2,
    );
    for (const cell of [(i + 1) % cells, (i + cells - 1) % cells]) {
      set(r, 2 * cell, 1, 1);
      set(r + 1, 2 * cell + 1, 1, 1);
    }
  }
  const submitted = new Map<number, Formula>();
  for (const e of raw.symbolicEntries) {
    if (
      !Array.isArray(e) ||
      e.length !== 3 ||
      !idx(e[0], size) ||
      !idx(e[1], size)
    )
      return pending("Malformed sparse matrix coordinate.");
    const key = e[0] * size + e[1],
      f = normalize(e[2]);
    if (f === undefined || submitted.has(key))
      return pending("Duplicate coordinate or malformed symbolic entry.");
    submitted.set(key, f);
  }
  for (const key of new Set([...expected.keys(), ...submitted.keys()])) {
    const f = submitted.get(key) ?? 0,
      g = expected.get(key) ?? 0,
      names = [...symbols(f, symbols(g))];
    if (names.some((v) => !variables.includes(v)))
      return pending("Unknown state symbol in the candidate Jacobian.");
    const ring = new SparseRing(names.length ? names : [variables[0]], "lex"),
      l = expand(ring, f),
      r = expand(ring, g);
    if (!l || !r)
      return pending(
        "A matrix entry lies outside the exact polynomial fragment.",
      );
    const residual = l.sub(r);
    if (residual.terms.length) {
      const witness = nonzeroPoint(residual);
      for (const name of variables)
        witness[name] ??= { numerator: "0", denominator: "1" };
      return {
        status: "refuted",
        reason: "A partial derivative differs at the recorded rational state.",
        point: witness,
        artifact: { row: Math.floor(key / size), column: key % size },
      };
    }
  }
  const observed = new Set<number>();
  for (const e of raw.entries) {
    if (
      !Array.isArray(e) ||
      e.length !== 3 ||
      !idx(e[0], size) ||
      !idx(e[1], size) ||
      !Number.isFinite(e[2])
    )
      return pending("Malformed compiled sample.");
    const key = e[0] * size + e[1],
      want = pointValues.get(key) ?? 0;
    if (
      observed.has(key) ||
      Math.abs(e[2] - want) > 1e-12 * (1 + Math.abs(want))
    )
      return pending(
        "Recorded sample disagrees with the certified polynomial matrix.",
      );
    observed.add(key);
  }
  if ([...pointValues].some(([k, v]) => v !== 0 && !observed.has(k)))
    return pending("Compiled sample omitted a nonzero entry.");
  return {
    status: "proven",
    reason:
      "Each symbolic partial derivative equals the periodic stencil as a polynomial identity in the real state variables.",
    artifact: {
      shape: [size, size],
      stateOrder: variables,
      nonzeroEntries: expected.size,
      implicitZeros: size * size - expected.size,
      reactionGradient: ["2*u_i*v_i", "u_i^2"],
      diffusionStencil: [1, -2, 1],
      scope: "symbolic matrix at all real states",
      samplePoint: 7,
    },
  };
}

function checkSum(cells: number, raw: unknown): Verdict {
  let p: bigint, q: bigint;
  if (typeof raw === "number" && Number.isSafeInteger(raw)) {
    p = BigInt(raw);
    q = 1n;
  } else if (
    Array.isArray(raw) &&
    raw.length === 3 &&
    ["Rational", "Divide"].includes(raw[0]) &&
    Number.isSafeInteger(raw[1]) &&
    Number.isSafeInteger(raw[2]) &&
    raw[2] !== 0
  ) {
    p = BigInt(raw[1]);
    q = BigInt(raw[2]);
  } else
    return pending("An exact rational finite sum is required for equality.");
  // At the prescribed points v_i=2u_i. The sum of the two diagonal
  // entries in a cell is 3u_i²−8, with u_i=(100i+k)/1000.
  const n = BigInt(cells),
    m = 1000n,
    S = (t: bigint) => (t * (t + 1n)) / 2n,
    T = (t: bigint) => (t * (t + 1n) * (2n * t + 1n)) / 6n;
  const exact =
    3n * (10000n * m * T(n) + 200n * S(n) * S(m) + n * T(m)) -
    8n * 1000000n * n * m;
  const artifact = {
    diagonal: "3*((100*i+k)/1000)^2-8",
    cells,
    points: [1, 1000],
    expected: rational(exact, 1000000n).map(String),
  };
  return p * 1000000n === q * exact
    ? {
        status: "proven",
        reason:
          "The exact trace sum agrees with the closed sums of the linear and quadratic state coordinates.",
        artifact,
      }
    : {
        status: "refuted",
        reason: "The submitted rational differs from the exact finite sum.",
        artifact,
        point: {},
      };
}

export function brusselatorResult(source: {
  recipe?: unknown;
  domains?: unknown;
  premises?: unknown;
  command?: unknown;
  relation?: unknown;
}) {
  const r = source.recipe;
  if (
    !object(r) ||
    r.kind !== "brusselator_jacobian" ||
    typeof r.cells !== "number" ||
    !validSize(r.cells) ||
    r.D !== 1 ||
    r.boundary !== "periodic" ||
    r.order !== "u1,v1,...,uN,vN" ||
    !sameList(r.rhs, rhsText) ||
    !sameList(r.point, pointText) ||
    Object.keys(r).some(
      (k) =>
        ![
          "kind",
          "cells",
          "output",
          "points",
          "boundary",
          "order",
          "D",
          "rhs",
          "point",
        ].includes(k),
    ) ||
    source.command != null ||
    (source.relation != null && source.relation !== "defined_and_equal") ||
    (source.premises != null && !sameList(source.premises, [])) ||
    (source.domains != null &&
      (!object(source.domains) || Object.keys(source.domains).length > 0))
  )
    return;
  const cells = r.cells,
    build = r.output === "callable";
  if (
    build
      ? !sameList(r.points, [7])
      : r.output !== "trace sum" ||
        !object(r.points) ||
        r.points.from !== 1 ||
        r.points.to !== 1000 ||
        Object.keys(r.points).length !== 2
  )
    return;
  return {
    get value() {
      const program = compileBrusselator(cells);
      if (!build) return program.traceSum();
      const sample = coordinateValues(cells, 7);
      return {
        kind: "compiled_jacobian_sample",
        shape: [2 * cells, 2 * cells],
        pointIndex: 7,
        variables: program.variables,
        symbolicEntries: program.symbolicEntries,
        entries: program.evaluate(program.variables.map((v) => sample[v])),
      };
    },
    assess: (v: unknown): Verdict =>
      build ? checkJacobian(cells, v) : checkSum(cells, v),
  };
}
