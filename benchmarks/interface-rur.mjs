// Read original workload declarations at the pin even if the working tree changed.
import { execFileSync } from "node:child_process";
import assert from "node:assert/strict";
import { pin, families } from "./workload.mjs";
import { parse } from "../prototypes/guided-integration/notation.ts";
import { realAlgebra } from "../cas/real-algebra.mjs";
import { realContext } from "../cas/mathjson.ts";
import { makeTrace } from "../cas/trace.ts";
import { coverageDisplay } from "./coverage-display.mjs";

const read = (checkout, file) => {
  if (!checkout)
    throw Error("Set BENCHMARK_CHECKOUT to a checkout of the pinned workload");
  return execFileSync("git", ["-C", checkout, "show", pin + ":" + file], {
    encoding: "utf8",
  });
};
const strings = (text) =>
  [...text.matchAll(/"(?:[^"\\]|\\.)*"/g)].map(([s]) => JSON.parse(s));

export function rurJobs(checkout = process.env.BENCHMARK_CHECKOUT) {
  const code = read(checkout, "J_rur/problems.jl");
  const names = strings(code.match(/^for name in \(([^)]*)\)/m)[1]);
  const systems = read(checkout, "G_groebner/inputs.jl");
  const byName = new Map();
  for (const [, name, vars, polys] of systems.matchAll(
    /\(name = "([^"]+)", vars = (\[[^\]]*\]),\s*polys = \[([\s\S]*?)\]\)/g,
  )) {
    byName.set(name, { vars: JSON.parse(vars), polys: strings(polys) });
  }
  assert.equal(names.length, families.J);
  return names.map((name, i) => {
    const { vars, polys } = byName.get(name);
    assert.equal(vars.length, polys.length);
    const command = [
      "RationalUnivariateRepresentation",
      ["List", ...polys.map((p) => parse(p, vars))],
      ["List", ...vars],
      "RationalNumbers",
    ];
    return {
      id: "J" + (i + 1),
      family: "J",
      index: i + 1,
      original: name + " over Q",
      operation: "coverage_probe",
      source: {
        command,
        domains: Object.fromEntries(vars.map((v) => [v, "complex"])),
        relation: "complete_solution_set",
        coefficientField: "QQ",
        polynomials: polys,
        variables: vars,
        requested: [
          "separating_form",
          "eliminant",
          "lifting_denominator",
          "coordinate_maps",
          "real_solutions",
        ],
      },
    };
  });
}

export function interfaceApplicability(
  checkout = process.env.BENCHMARK_CHECKOUT,
) {
  const code = read(checkout, "A_interfaces/problems.jl");
  const inputs = [...code.matchAll(/^    \("([^"]+)", V ->/gm)].map(
    ([, s]) => s,
  );
  const paths = [...code.matchAll(/\(:interface_(\w+), "([^"]+)"\)/g)];
  const ffi = [
    ...read(checkout, "A_ffi/run.jl").matchAll(
      /^    Case\("([^"]+)", :(\w+),/gm,
    ),
  ];
  assert.equal(ffi.length, families.A_ffi);
  assert.equal(inputs.length * paths.length, families.A_interfaces);
  function job(family, index, original, path, input, reason) {
    const metadata = {
      path,
      input,
      applicable: !reason,
      ...(reason ? { reason } : {}),
    };
    return {
      id: family + index,
      family,
      index,
      original,
      operation: "interface_measurement",
      ...metadata,
      source: {
        interface: metadata,
        ...(!reason
          ? {
              command: ["Expand", parse(input, ["x", "y"])],
              domains: { x: "real", y: "real" },
              relation: "defined_and_equal",
            }
          : {}),
      },
    };
  }
  const jobs = ffi.map(([, title, command], i) =>
    job(
      "A_ffi",
      i + 1,
      title,
      "giac_jl_dispatch",
      command,
      "The measured dispatch levels require the Giac.jl wrappers and CxxWrap binding on native Gen objects.",
    ),
  );
  let index = 0;
  for (const [, path, label] of paths) {
    const reason = ["session", "cold"].includes(path)
      ? "The pinned " +
        label +
        " path is implemented by the Maxima and FriCAS process adapters. This backend uses an in-process JavaScript API."
      : undefined;
    for (const input of inputs)
      jobs.push(
        job(
          "A_interfaces",
          ++index,
          "expand " + input + " [" + label + "]",
          path,
          input,
          reason,
        ),
      );
  }
  return jobs;
}

// The benchmark separately samples the answer at these three (x,y) points.
// The symbolic assessment uses exact polynomial and output form checks.
const points = [
  [0.37, -1.21],
  [-1.53, 0.44],
  [2.11, 1.05],
];
const scalar = (f, [x, y]) => {
  if (typeof f === "number") return f;
  if (f === "x") return x;
  if (f === "y") return y;
  if (!Array.isArray(f)) return NaN;
  const v = f.slice(1).map((a) => scalar(a, [x, y]));
  switch (f[0]) {
    case "Add":
      return v.reduce((a, b) => a + b, 0);
    case "Multiply":
      return v.reduce((a, b) => a * b, 1);
    case "Subtract":
      return v[0] - v[1];
    case "Square":
      return v[0] ** 2;
    case "Power":
      return v[0] ** v[1];
    case "Negate":
      return -v[0];
    default:
      return NaN;
  }
};
export function judgeInterface(input, output) {
  for (const pt of points) {
    const a = scalar(input, pt),
      b = scalar(output, pt);
    if (!Number.isFinite(a) || !Number.isFinite(b)) return "unverified";
    if (Math.abs(a - b) > 1e-10 + 1e-8 * Math.max(Math.abs(a), Math.abs(b)))
      return "wrong";
  }
  return "verified_numeric";
}
export async function replayInterface(source, raw, receipt) {
  const { interface: metadata, ...problem } = source;
  assert.ok(metadata.applicable && ["text", "object"].includes(metadata.path));
  assert.deepEqual(problem.command, [
    "Expand",
    parse(metadata.input, ["x", "y"]),
  ]);
  const study = realAlgebra(problem);
  if (!study)
    throw Error("Interface input outside the exact real expansion checker");
  const { variables, dictionaries } = realContext(Object.keys(problem.domains));
  const input = {
    latex: coverageDisplay(problem.command),
    source: { syntax: "json", text: JSON.stringify(source) },
  };
  const output = {
    latex: coverageDisplay(raw),
    source: { syntax: "MathJSON", text: JSON.stringify(raw) },
  };
  return {
    value: raw,
    trace: await makeTrace(
      input,
      output,
      raw,
      receipt,
      "compute",
      problem.relation,
      study.assess(raw),
      "exact polynomial coefficient comparison and expanded form",
      variables,
      dictionaries,
    ),
  };
}
export async function evaluateInterface(
  { source, mode, budgetMs },
  createEngine,
  onAttempt,
) {
  const { interface: metadata, ...problem } = source;
  const { input, path, applicable, reason } = metadata;
  if (!applicable)
    return {
      outcome: "inapplicable",
      benchmarkVerdict: "inapplicable",
      reason,
    };
  assert.ok(path === "object" || path === "text");
  function attempt(isKernel) {
    const backend = isKernel ? undefined : createEngine();
    const text = path === "text";
    const object = text
      ? undefined
      : isKernel
        ? source.command[1]
        : backend.engine.box(source.command[1]);
    const receipt = {
      id: isKernel ? "kernel" : "compute-engine",
      engine: isKernel ? "checked-cas" : "Compute Engine",
      version: isKernel ? "0.1.0" : backend.version,
      command: JSON.stringify(source.command),
      representation: "MathJSON",
      ...(text ? { native: [{ syntax: "polynomial text", text: input }] } : {}),
      settings: {
        interface: path,
        ...(isKernel ? {} : { timeLimit: budgetMs }),
      },
    };
    onAttempt(receipt);
    function measure() {
      const start = process.hrtime.bigint();
      const expression = text ? parse(input, ["x", "y"]) : object;
      const command = ["Expand", expression];
      const raw = isKernel
        ? realAlgebra({ ...problem, command })?.value
        : backend.engine.box(command).evaluate().json;
      return { raw, ns: Number(process.hrtime.bigint() - start) };
    }
    const { raw, ns: nanoseconds } = measure();
    const samples = Array.from({ length: 9 }, () => measure().ns);
    const median = samples.toSorted((a, b) => a - b)[4];
    return {
      receipt,
      raw,
      measurement: {
        path,
        unit: "ns",
        nanoseconds,
        warmSamplesNs: samples,
        warmMedianNs: median,
        scope:
          "one local JS adapter call including expansion" +
          (text
            ? " and text parsing"
            : ", with input object prepared before timing"),
      },
    };
  }
  let result = attempt(mode !== "compute-engine");
  if (result.raw === undefined && mode === "kernel-with-fallback")
    result = attempt(false);
  if (result.raw === undefined)
    return {
      outcome: "unsupported",
      benchmarkVerdict: "unavailable",
      interfaceTiming: result.measurement,
    };
  const checked = await replayInterface(source, result.raw, result.receipt);
  return {
    outcome: "answer",
    benchmarkVerdict: judgeInterface(source.command[1], result.raw),
    interfaceTiming: result.measurement,
    ...checked,
  };
}

export { assessRurLifting } from "../cas/rur.mjs";
