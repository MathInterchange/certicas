import {
  basePowerDerivative,
  exponentPowerDerivative,
  checkExpandedPowerDerivative,
} from "../cas/expanded-power-derivative.ts";
import {
  checkEvaluation,
  checkCompiledValues,
  evaluationAccuracy,
} from "../cas/evaluation-enclosure.ts";
import { sineCosineTaylor } from "../cas/composed-taylor.ts";
import { createHash } from "node:crypto";
import { isDeepStrictEqual } from "node:util";
import { gzipSync, gunzipSync } from "node:zlib";
import { createRequire } from "node:module";
import { makeTrace } from "../cas/trace.ts";
import { realContext } from "../cas/mathjson.ts";
const requireCE = createRequire(
  new URL(
    "../prototypes/polynomial-factorization/package.json",
    import.meta.url,
  ),
);
const point = { x: 0.37, y: 0.83, z: 1.21, w: 0.61, a: 0.9, b: 1.3, c: 0.7 };
const callVars = ["x", "y", "z", "a", "b", "c"];
const treeBlob = "f232aa13c24c3dd437d6df33b522d40b467e1ad2",
  seed = 20261120;
const sha = (b) => createHash("sha256").update(b).digest("hex");
const treeSpecs = {
  1000: [
    2264,
    "6445934776400a208a145c7558e5770898ad53d16377078b69f4ea397cba2beb",
  ],
  10000: [
    22529,
    "3a41b941e8641919365f4a406f3bd557a3cc2520cdc388ec61dc904582291256",
  ],
  100000: [
    224854,
    "c9b5ac186dbccf1475d660365d11e311354e8692967c972982036e2dc8f00a3b",
  ],
};
// Computed with tree_eval on the Julia trees pinned by treeBlob, using ipoint_c,
// then the substitution, then call_points()[1,500,1000], in that order.
const juliaSamples = {
  1000: [
    -9.161858296595092, -22.059075749770653, -9.392004012295283,
    -9.096711903199264, -8.908977656690144,
  ],
  10000: [
    45895.93326050586, -2362.1945048253165, 38558.6643849094, 94435.10306915567,
    59859.539665289114,
  ],
  100000: [4.453837279901276e13, -2.1607514956849583e12],
};
const terms = ["x", "y", "z", "w"],
  replacement = ["Multiply", 2, ["Sin", "b"]];
const tower = [
  "Power",
  ["Add", ["Power", "x", "y"], ["Power", "y", "z"], ["Power", "z", "x"]],
  50,
];
const series = ["Sin", ["Cos", ["Add", 1, "x"]]];
const basic = [
  ...[8, 16, 24, 32].map((n) => [
    "expand (x+y+z+w)^" + n,
    { op: "expand", expression: ["Power", ["Add", ...terms], n] },
  ]),
  [
    "d/dx expand((x^y+y^z+z^x)^50)",
    { op: "expand_diff", expression: tower, variable: "x" },
  ],
  [
    "series sin(cos(1+x)), order 15",
    { op: "series", expression: series, variable: "x", center: 0, order: 15 },
  ],
];
const trees = [];
for (const op of ["subs", "eval", "codegen"])
  for (const leaves of op === "codegen"
    ? [1000, 10000]
    : [1000, 10000, 100000]) {
    const [nodes, sha256] = treeSpecs[leaves],
      tree = { generator: treeBlob, seed, leaves, nodes, sha256 };
    const workload =
      op === "subs"
        ? { rule: { a: replacement } }
        : op === "eval"
          ? { point }
          : {
              variables: callVars,
              calls: 1000,
              point,
              abscissa: "x*(1+0.0001*i), i=1,...,1000",
            };
    const name =
      op === "subs"
        ? "substitute a -> 2 sin b, tree of " + leaves + " leaves"
        : op === "eval"
          ? "evaluate tree of " + leaves + " leaves at a point"
          : "compile tree of " + leaves + " leaves, 1000 calls";
    trees.push([name, { op, tree, ...workload }]);
  }
function freeze(value) {
  if (value && typeof value === "object" && !Object.isFrozen(value)) {
    Object.values(value).forEach(freeze);
    Object.freeze(value);
  }
  return value;
}
export const scaleJobs = freeze(
  [...basic, ...trees].map(([original, source], i) => ({
    family: "I",
    id: "I" + (i + 1),
    index: i + 1,
    operation: "scale_workload",
    source,
    original,
  })),
);
function matchSource(source) {
  const job = scaleJobs.find((j) => isDeepStrictEqual(j.source, source));
  if (!job) throw Error("Unknown pinned I workload");
  return job;
}

// The Fenwick tree maps a rank in the Julia active vector to its original
// slot. Deleting a random element preserves the order of all surviving slots.
function randomTree({ leaves, nodes, sha256 }) {
  let state = seed;
  function choose(n) {
    state = (state * 48271) % 2147483647;
    return state % n;
  }
  const atoms = ["x", "y", "z", "a", "b", "c", 1, 2, 3],
    ops = ["Add", "Subtract", "Multiply", "Add", "Subtract"];
  const pool = Array.from({ length: leaves }, () => atoms[choose(9)]);
  const fenwick = new Int32Array(leaves + 1);
  for (let i = 1; i <= leaves; i++) fenwick[i] = i & -i;
  const top = 2 ** Math.floor(Math.log2(leaves));
  function slot(rank) {
    let j = 0;
    for (let step = top; step; step >>= 1) {
      const k = j + step;
      if (k <= leaves && fenwick[k] <= rank) {
        j = k;
        rank -= fenwick[k];
      }
    }
    return j;
  }
  let n = leaves,
    count = n;
  while (n > 1) {
    count++;
    if (choose(5) === 0) {
      const i = slot(choose(n));
      pool[i] = [choose(2) === 0 ? "Sin" : "Cos", pool[i]];
    } else {
      const i = choose(n);
      let j = choose(n - 1);
      if (j >= i) j++;
      const l = slot(i),
        r = slot(j);
      pool[l] = [ops[choose(5)], pool[l], pool[r]];
      pool[r] = null;
      for (let k = r + 1; k <= leaves; k += k & -k) fenwick[k]--;
      n--;
    }
  }
  const tree = pool[slot(0)];
  const token = { Add: "+", Subtract: "-", Multiply: "*" };
  function text(f) {
    if (!Array.isArray(f)) return String(f);
    if (f.length === 2) return f[0].toLowerCase() + "(" + text(f[1]) + ")";
    return "(" + text(f[1]) + token[f[0]] + text(f[2]) + ")";
  }
  if (count !== nodes || sha(text(tree)) !== sha256)
    throw Error("Seeded tree differs from the pinned Julia input bytes");
  return tree;
}
const fact = [1n];
for (let n = 1; n <= 50; n++) fact.push(BigInt(n) * fact[n - 1]);
const literal = (n) =>
  n <= BigInt(Number.MAX_SAFE_INTEGER) ? Number(n) : { num: String(n) };
const sum = (xs) =>
  xs.length === 0 ? 0 : xs.length === 1 ? xs[0] : ["Add", ...xs];
const product = (xs) =>
  xs.length === 0 ? 1 : xs.length === 1 ? xs[0] : ["Multiply", ...xs];
const power = (x, n) => (n === 1 ? x : ["Power", x, n]);
function expanded(variables, n) {
  const result = [];
  function visit(left, powers) {
    if (powers.length < variables.length - 1) {
      for (let e = 0; e <= left; e++) visit(left - e, [...powers, e]);
      return;
    }
    const exponents = [...powers, left],
      coefficient = fact[n] / exponents.reduce((a, v) => a * fact[v], 1n);
    result.push(
      product([
        ...(coefficient === 1n ? [] : [literal(coefficient)]),
        ...exponents.flatMap((e, i) => (e ? [power(variables[i], e)] : [])),
      ]),
    );
  }
  visit(n, []);
  return sum(result);
}
function diff(f) {
  if (f === "x") return 1;
  if (!Array.isArray(f)) return 0;
  const [h, ...args] = f;
  if (h === "Add") return sum(args.map(diff).filter((v) => v !== 0));
  if (h === "Multiply")
    return sum(
      args.flatMap((v, i) => {
        const d = diff(v);
        return d === 0
          ? []
          : [
              product(
                args.map((a, j) => (j === i ? d : a)).filter((a) => a !== 1),
              ),
            ];
      }),
    );
  if (h === "Power") {
    const [base, e] = args;
    if (typeof e === "number") {
      const d = diff(base);
      if (d === 0) return 0;
      return product([
        e,
        ...(e === 1 ? [] : [power(base, e - 1)]),
        ...(d === 1 ? [] : [d]),
      ]);
    }
    if (base === "x" && e === "y") return basePowerDerivative;
    if (base === "z" && e === "x") return exponentPowerDerivative;
    if (base === "y" && e === "z") return 0;
  }
  throw Error("Unsupported derivative node in expanded workload");
}
function seriesStudy(source) {
  return sineCosineTaylor(
    source.expression,
    source.variable,
    source.center,
    source.order,
  );
}
function substitute(f) {
  if (!Array.isArray(f)) return f === "a" ? replacement : f;
  return [f[0], ...f.slice(1).map(substitute)];
}
function evaluate(f, p) {
  if (typeof f === "number") return f;
  if (typeof f === "string") return p[f];
  if (typeof f?.num === "string") return Number(f.num);
  if (!Array.isArray(f)) return NaN;
  const [h, l, r] = f;
  if (h === "Which") return evaluate(evaluate(l, p) ? r : f[4], p);
  if (h === "Equal") return Number(evaluate(l, p) === evaluate(r, p));
  if (h === "Add")
    return f.slice(1).reduce((total, a) => total + evaluate(a, p), 0);
  if (h === "Multiply")
    return f.slice(1).reduce((total, a) => total * evaluate(a, p), 1);
  const a = evaluate(l, p);
  switch (h) {
    case "Subtract":
      return a - evaluate(r, p);
    case "Negate":
      return -a;
    case "Divide":
    case "Rational":
      return a / evaluate(r, p);
    case "Power":
      return a ** evaluate(r, p);
    case "Square":
      return a * a;
    case "Ln":
      return Math.log(a);
    case "Sin":
      return Math.sin(a);
    case "Cos":
      return Math.cos(a);
    default:
      return NaN;
  }
}
// Compile the tree to a postfix stack program once; each run evaluates the
// compiled instructions at its own point without retraversing the input tree.
function compileTree(f) {
  const program = [],
    operands = [];
  const ops = { Add: 1, Subtract: 2, Multiply: 3, Sin: 4, Cos: 5 };
  function emit(f) {
    if (Array.isArray(f)) {
      f.slice(1).forEach(emit);
      program.push(ops[f[0]]);
      operands.push(0);
    } else {
      program.push(typeof f === "number" ? 0 : 6);
      operands.push(typeof f === "number" ? f : callVars.indexOf(f));
    }
  }
  emit(f);
  const stack = new Float64Array(program.length);
  function run(coords) {
    let p = 0;
    for (let i = 0; i < program.length; i++) {
      switch (program[i]) {
        case 0:
          stack[p++] = operands[i];
          break;
        case 1:
          stack[p - 2] += stack[p - 1];
          p--;
          break;
        case 2:
          stack[p - 2] -= stack[p - 1];
          p--;
          break;
        case 3:
          stack[p - 2] *= stack[p - 1];
          p--;
          break;
        case 4:
          stack[p - 1] = Math.sin(stack[p - 1]);
          break;
        case 5:
          stack[p - 1] = Math.cos(stack[p - 1]);
          break;
        case 6:
          stack[p++] = coords[operands[i]];
          break;
      }
    }
    return stack[0];
  }
  return { run, bytecode: { program, operands } };
}
const derivativePoint = { x: 1.1, y: 0.7, z: 1.3 },
  seriesPoint = { x: 0.05 };
const samplePoint = (op) =>
  op === "expand_diff"
    ? derivativePoint
    : op === "series"
      ? seriesPoint
      : point;
function calls(run, named) {
  const points = Array.from({ length: 1000 }, (_, k) => {
    const coordinates = callVars.map((v) =>
      v === "x" ? point.x * (1 + 1e-4 * (k + 1)) : point[v],
    );
    return named
      ? Object.fromEntries(callVars.map((v, i) => [v, coordinates[i]]))
      : coordinates;
  });
  const start = performance.now(),
    values = points.map((p) => run(p));
  return { values, elapsedSeconds: (performance.now() - start) / 1000 };
}
function native(source, tree) {
  const { op, expression } = source;
  if (op === "eval") return { value: evaluate(tree, point) };
  if (op === "codegen") {
    const { run, bytecode } = compileTree(tree);
    return { value: { ...calls(run, false), bytecode } };
  }
  let value;
  if (op === "expand") value = expanded(terms, expression[2]);
  else if (op === "expand_diff")
    value = diff(expanded(expression[1].slice(1), expression[2]));
  else if (op === "series") value = seriesStudy(source).value();
  else value = substitute(tree);
  return { value, sample: evaluate(value, samplePoint(op)) };
}
function ceNumber(box) {
  const n = box.N().numericValue;
  if (typeof n === "number") return n;
  return n && n.im === 0 ? Number(n.re) : NaN;
}
function ceCompute(source, tree, engine) {
  const { op } = source,
    expr = engine.box(tree ?? source.expression);
  let result;
  if (op === "eval") {
    result = expr.subs(point).N();
    return { value: result.json, number: ceNumber(result) };
  }
  if (op === "codegen") {
    const { compile } = requireCE("@cortex-js/compute-engine"),
      compiled = compile(expr, { to: "javascript" });
    if (!compiled.success || typeof compiled.run !== "function")
      return { unresolved: "JavaScript compilation failed" };
    return { value: calls((p) => compiled.run(p), true) };
  }
  if (op === "expand") result = engine.box(["Expand", expr]).evaluate();
  else if (op === "expand_diff")
    result = engine
      .box(["D", engine.box(["Expand", expr]).evaluate(), "x"])
      .evaluate();
  else if (op === "series")
    result = engine.box(["Normal", ["Series", expr, "x", 0, 15]]).evaluate();
  else result = expr.subs({ a: engine.box(replacement) });
  if (
    result.has("Error") ||
    ["Expand", "D", "Normal", "Series"].some((h) => result.has(h))
  )
    return { unresolved: "Operation remained unevaluated", value: result.json };
  return { value: result.json, sample: ceNumber(result.subs(samplePoint(op))) };
}
function pack(value) {
  const bytes = Buffer.from(JSON.stringify(value));
  return {
    encoding: "gzip-base64",
    mediaType: "application/json",
    sha256: sha(bytes),
    length: bytes.length,
    data: gzipSync(bytes).toString("base64"),
  };
}
function unpack(archive) {
  if (
    archive?.encoding !== "gzip-base64" ||
    archive.mediaType !== "application/json" ||
    !Number.isSafeInteger(archive.length) ||
    archive.length < 1 ||
    archive.length > 64 * 1024 * 1024
  )
    throw Error("Invalid scale proposal archive");
  const bytes = gunzipSync(Buffer.from(archive.data, "base64"), {
    maxOutputLength: archive.length,
  });
  if (bytes.length !== archive.length || sha(bytes) !== archive.sha256)
    throw Error("Corrupt scale proposal archive");
  return JSON.parse(bytes);
}
const near = (a, b, relative = 1e-8) =>
  Number.isFinite(a) &&
  Math.abs(a - b) <= 1e-10 + relative * Math.max(Math.abs(a), Math.abs(b));
const addends = (f) => (Array.isArray(f) && f[0] === "Add" ? f.slice(1) : [f]);
function grade(source, value, raw) {
  const { op, tree } = source,
    sample = raw.sample;
  if (op === "codegen") {
    if (!Array.isArray(value?.values)) return "unverified";
    if (value.values.length !== 1000) return "wrong";
    return [0, 499, 999].every((k, i) =>
      near(value.values[k], juliaSamples[tree.leaves][2 + i]),
    )
      ? "verified"
      : "wrong";
  }
  if (op === "eval") {
    if (typeof raw.number !== "number") return "unverified";
    return near(raw.number, juliaSamples[tree.leaves][0])
      ? "verified"
      : "wrong";
  }
  const n = source.expression?.[2];
  if (
    op === "expand" &&
    addends(value).length !== ((n + 1) * (n + 2) * (n + 3)) / 6
  )
    return "wrong";
  if (op === "series" && /"(BigO|Series|Order)"/.test(JSON.stringify(value)))
    return "unsolved";
  if (typeof sample !== "number") return "unverified";
  if (op === "expand")
    return near(sample, (point.x + point.y + point.z + point.w) ** n)
      ? "verified"
      : "wrong";
  if (op === "series")
    return Math.abs(sample - Math.sin(Math.cos(1.05))) <= 1e-12
      ? "verified"
      : "wrong";
  if (op === "expand_diff") {
    const f = (x) => (x ** 0.7 + 0.7 ** 1.3 + 1.3 ** x) ** 50,
      h = 1e-6;
    return near(sample, (f(1.1 + h) - f(1.1 - h)) / (2 * h), 1e-5)
      ? "verified"
      : "wrong";
  }
  return near(sample, juliaSamples[tree.leaves][1]) ? "verified" : "wrong";
}
const pending = (reason, obligation) => ({
  status: "unchecked",
  reason,
  open: [obligation],
});
function exactInteger(f) {
  if (typeof f === "number" && Number.isSafeInteger(f)) return BigInt(f);
  if (typeof f?.num === "string" && /^[0-9]{1,40}$/.test(f.num))
    return BigInt(f.num);
}
function choose(n, k) {
  let v = 1n;
  for (let i = 1; i <= k; i++) v = (v * BigInt(n - i + 1)) / BigInt(i);
  return v;
}
function checkExpansion(source, value) {
  const n = source.expression[2],
    seen = new Set(),
    expected = ((n + 1) * (n + 2) * (n + 3)) / 6;
  const incomplete = () =>
    pending(
      "A coefficient, a distinct exponent tuple or a collected monomial remains unverified.",
      "multinomial_coefficients_and_full_support",
    );
  for (const term of addends(value)) {
    const powers = [0, 0, 0, 0];
    let coefficient = 1n;
    function accumulate(f) {
      const c = exactInteger(f);
      if (c !== undefined) {
        coefficient *= c;
        return true;
      }
      if (typeof f === "string" && terms.includes(f)) {
        powers[terms.indexOf(f)]++;
        return true;
      }
      if (!Array.isArray(f)) return false;
      if (f[0] === "Multiply" && f.length >= 3)
        return f.slice(1).every(accumulate);
      const e =
        f[0] === "Square" && f.length === 2
          ? 2
          : f[0] === "Power" && f.length === 3
            ? f[2]
            : undefined;
      if (!terms.includes(f[1]) || !Number.isSafeInteger(e) || e <= 0 || e > n)
        return false;
      powers[terms.indexOf(f[1])] += e;
      return true;
    }
    if (
      !accumulate(term) ||
      powers.reduce((a, b) => a + b, 0) !== n ||
      seen.has(powers.join(","))
    )
      return incomplete();
    let target = 1n,
      left = n;
    for (const e of powers) {
      target *= choose(left, e);
      left -= e;
    }
    if (target !== coefficient) return incomplete();
    seen.add(powers.join(","));
  }
  if (seen.size !== expected) return incomplete();
  return {
    status: "proven",
    reason:
      "Each degree-n exponent tuple occurs once with the exact product of successive binomial coefficients.",
    artifact: {
      degree: n,
      variables: terms,
      distinctMonomials: expected,
      coefficientRule: "C(n,i) C(n-i,j) C(n-i-j,k)",
    },
  };
}
function isSubstitution(original, candidate) {
  if (!Array.isArray(original))
    return original === "a"
      ? Array.isArray(candidate) &&
          candidate.length === 3 &&
          candidate[0] === "Multiply" &&
          candidate[1] === 2 &&
          Array.isArray(candidate[2]) &&
          candidate[2].length === 2 &&
          candidate[2][0] === "Sin" &&
          candidate[2][1] === "b"
      : original === candidate;
  return (
    Array.isArray(candidate) &&
    original.length === candidate.length &&
    original[0] === candidate[0] &&
    original.slice(1).every((f, i) => isSubstitution(f, candidate[i + 1]))
  );
}
// Decode the archived postfix instructions backwards. Every instruction and
// operand must match its corresponding node, including subtraction order.
function matchesProgram(tree, code) {
  const program = code?.program,
    args = code?.operands;
  if (
    !Array.isArray(program) ||
    !Array.isArray(args) ||
    args.length !== program.length
  )
    return false;
  let i = program.length;
  const ops = [
    "Literal",
    "Add",
    "Subtract",
    "Multiply",
    "Sin",
    "Cos",
    "Variable",
  ];
  function decode(f) {
    if (i === 0) return false;
    const j = --i,
      op = ops[program[j]];
    if (!Number.isSafeInteger(program[j])) return false;
    if (typeof f === "number") return op === "Literal" && args[j] === f;
    if (typeof f === "string")
      return (
        op === "Variable" &&
        callVars[args[j]] === f &&
        Number.isSafeInteger(args[j])
      );
    if (op !== f[0] || args[j] !== 0) return false;
    for (let k = f.length - 1; k >= 1; k--) if (!decode(f[k])) return false;
    return true;
  }
  return decode(tree) && i === 0;
}
function assess(source, value, tree) {
  if (source.op === "expand") return checkExpansion(source, value);
  if (source.op === "subs") {
    if (isSubstitution(tree, value))
      return {
        status: "proven",
        reason:
          "Every input node and every occurrence of the free symbol matched capture-free substitution.",
        artifact: {
          originalTree: source.tree.sha256,
          originalNodes: source.tree.nodes,
          rule: source.rule,
        },
      };
    return pending(
      "The returned symbolic tree requires additional identities after substitution.",
      "exact_substitution_equivalence",
    );
  }
  if (source.op === "expand_diff")
    return checkExpandedPowerDerivative(
      source.expression,
      source.variable,
      value,
    );
  if (source.op === "series") return seriesStudy(source).assess(value);
  if (
    source.op === "codegen" &&
    Array.isArray(value?.values) &&
    value.values.length === source.calls &&
    matchesProgram(tree, value.bytecode)
  ) {
    const { x, ...fixed } = Object.fromEntries(
      source.variables.map((v) => [v, source.point[v]]),
    );
    const xs = Array.from(
      { length: source.calls },
      (_, i) => x * (1 + 0.0001 * (i + 1)),
    );
    const checked = checkCompiledValues(tree, fixed, xs, value.values);
    if (checked.status === "proven")
      return {
        ...checked,
        reason:
          "The archived postfix program decodes to the original tree. " +
          checked.reason,
        artifact: {
          ...checked.artifact,
          treeDigest: source.tree.sha256,
          instructions: value.bytecode.program.length,
        },
      };
    return checked;
  }
  return pending(
    "The compiled program and its numerical results still need verification.",
    "compiled_program_and_evaluation_error",
  );
}
function sampleObservation(value) {
  return Number.isFinite(value) ? value : null;
}
function archive(result, source) {
  return {
    archive: pack(result.value),
    ...(source.op === "eval"
      ? { number: sampleObservation(result.number ?? result.value) }
      : source.op === "codegen"
        ? {}
        : { sample: sampleObservation(result.sample) }),
  };
}
async function checked(source, raw, receipt, tree) {
  const job = matchSource(source),
    value = unpack(raw.archive),
    assessment =
      source.op === "eval"
        ? checkEvaluation(tree, source.point, value, raw.number)
        : assess(source, value, tree);
  const vars = source.tree
    ? callVars
    : source.op === "expand"
      ? terms
      : source.op === "series"
        ? ["x"]
        : ["x", "y", "z"];
  const { variables, dictionaries } = realContext(vars);
  const summary = {
    archiveSha256: raw.archive.sha256,
    bytes: raw.archive.length,
    ...(raw.sample != null ? { sample: raw.sample } : {}),
    ...(source.op === "eval" ? { number: raw.number } : {}),
    ...(source.op === "codegen"
      ? {
          calls: value.values?.length ?? 0,
          elapsedSeconds: value.elapsedSeconds,
        }
      : {}),
    ...(source.op === "expand" ? { terms: addends(value).length } : {}),
  };
  const input = {
    latex:
      "\\text{" + job.original.replace(/[^a-zA-Z0-9 ,=+.>^()-]/g, " ") + "}",
    source: {
      syntax: "json",
      text: JSON.stringify(
        ["eval", "codegen"].includes(source.op)
          ? { ...source, accuracy: evaluationAccuracy }
          : source,
      ),
    },
  };
  // Keep original producer bytes in proposal.raw. The expression source refers
  // to those bytes by digest rather than duplicating a 100,000-leaf tree.
  const expression = {
    latex:
      typeof value === "number"
        ? String(value)
        : "\\text{" +
          (source.op === "expand"
            ? "Polynomial with " + summary.terms + " terms"
            : "Recorded " + source.op + " result") +
          "}",
    source: { syntax: "json", text: JSON.stringify(summary) },
  };
  return {
    value: summary,
    benchmarkVerdict: grade(source, value, raw),
    trace: await makeTrace(
      input,
      expression,
      raw,
      receipt,
      source.op,
      source.op === "codegen"
        ? "compiled_expression_and_bounded_values"
        : source.op === "eval"
          ? "within_numerical_error"
          : "defined_and_equal",
      assessment,
      "scale workload checker",
      variables,
      dictionaries,
    ),
  };
}
export async function replayScale(source, raw, receipt) {
  matchSource(source);
  return checked(
    source,
    raw,
    receipt,
    source.tree ? randomTree(source.tree) : undefined,
  );
}
const methods = {
  expand: "Expand(expression)",
  expand_diff: "D(Expand(expression).evaluate(),x)",
  series: "Normal(Series(expression,x,0,15))",
  subs: "substitute a = 2 sin(b)",
  eval: "substitute point, numeric evaluation",
  codegen: "compile expression to a function and invoke at 1000 points",
};
export async function evaluateScale(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  matchSource(source);
  let tree;
  async function attempt(ce) {
    const backend = ce ? createEngine() : undefined;
    const receipt = {
      id: ce ? "compute-engine" : "kernel",
      engine: ce ? "Compute Engine" : "checked-cas",
      version: ce ? backend.version : "0.1.0",
      representation: "MathJSON",
      command: JSON.stringify({
        procedure: methods[source.op],
        request: source,
      }),
      settings: { timeLimit: budgetMs },
    };
    onAttempt(receipt);
    tree ??= source.tree ? randomTree(source.tree) : undefined;
    const result = ce
      ? ceCompute(source, tree, backend.engine)
      : native(source, tree);
    if (result.unresolved)
      return {
        outcome: "unevaluated",
        benchmarkVerdict: "unsolved",
        reason: result.unresolved,
        ...(result.value === undefined ? {} : { raw: pack(result.value) }),
      };
    return {
      outcome: "answer",
      ...(await checked(source, archive(result, source), receipt, tree)),
    };
  }
  if (mode === "compute-engine") return attempt(true);
  const first = await attempt(false);
  if (mode === "kernel" || first.trace?.summary.status === "valid")
    return first;
  process.send?.({ intermediate: first });
  process.send?.({ provisional: { ...first, selectedAttempt: 0 } });
  let second;
  try {
    second = await attempt(true);
  } catch (error) {
    second = {
      outcome: "error",
      benchmarkVerdict: "error",
      error: String(error),
    };
  }
  if (second.trace?.summary.status === "valid") return second;
  process.send?.({ intermediate: second });
  return { ...first, selectedAttempt: 0 };
}
