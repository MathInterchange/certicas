import { coveredPass } from "./stencil-coverage.mjs";
import {
  rankedIntegrals,
  unsupportedClasses,
} from "./integration-priorities.mjs";
// Fixed workload indices at the pinned revision. Index zero is a load measurement.
import { readFileSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { families, modes, pin, underdeterminedByStatement } from "./workload.mjs";
export { families, modes, pin } from "./workload.mjs";
import coverage from "./results/coverage-inventory.json" with { type: "json" };
export const odeCases = [
  "D8",
  ...Array.from({ length: 12 }, (_, i) => "E" + (63 + i)),
];
const categories = [
  "certified",
  "solvedUnchecked",
  "wrong",
  "unsupported",
  "incomplete",
  "unverified",
  "noAnswer",
  "notRun",
  "certifiedUngraded",
  "underdetermined",
];

export function category(row) {
  if (underdeterminedByStatement(row)) return "underdetermined";
  if (row.outcome === "inapplicable") return "inapplicable";
  if (row.outcome === "unsupported") return "unsupported";
  if (row.outcome !== "answer") return "noAnswer";
  const status = row.trace?.summary.status;
  if (row.benchmarkVerdict === "wrong" || status === "refuted") return "wrong";
  if (
    status === "valid" &&
    (row.benchmarkVerdict === "unverified" ||
      (row.benchmarkVerdict === "unsolved" &&
        row.benchmarkEvidence?.note?.startsWith("reference has no closed form;")))
  ) return "certifiedUngraded";
  if (row.benchmarkVerdict === "unsolved") return "incomplete";
  if (
    coveredPass(row) &&
    ["verified", "verified_numeric"].includes(row.benchmarkVerdict)
  )
    return "certified";
  return ["verified", "verified_numeric"].includes(row.benchmarkVerdict)
    ? "solvedUnchecked"
    : "unverified";
}
export function render(rows) {
  const lines = [
    "# Acceptance scoreboard",
    "",
    "Pinned revision `" +
      pin +
      "`. Each column counts distinct workload indices. A_ffi counts five inputs, each with several native interface timings. The mathematical and interface families are reported separately. See [raw comparisons](results/).",
    "",
    "A mathematical certificate is a valid checked trace. A benchmark pass is the verdict from the pinned workload. F/H passes with certificates additionally require a bound domain audit covering all usable real stencils and any required complex stencil. A scoped certificate with an outstanding domain check stays in the unchecked-pass column. Certified without verdict counts a valid domain receipt when the grader lacks enough usable points or explicitly excludes the reference. Each family row counts a workload once. F608 is underdetermined by its statement. The raw records preserve each backend’s observed outcome.",
    "",
  ];
  const seen = new Set();
  for (const row of rows) {
    const key = row.mode + "/" + row.family + "/" + row.index;
    if (
      row.pin !== pin ||
      !modes.includes(row.mode) ||
      !Object.hasOwn(families, row.family) ||
      !Number.isInteger(row.index) ||
      row.index < 1 ||
      row.index > families[row.family] ||
      seen.has(key)
    )
      throw Error("Invalid or duplicated workload " + key);
    seen.add(key);
  }
  lines.push(
    "## Mathematical workloads",
    "",
    "| Mode | Cases with records | Benchmark passes | Mathematical certificates | Passes with certificate | Passes still unchecked | Passes refuted | Certified without verdict | Underdetermined by statement |",
    "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
  );
  for (const mode of modes) {
    const math = rows.filter(
      (r) => r.mode === mode && !r.family.startsWith("A_"),
    );
    const passed = math.filter(
      (r) =>
        r.outcome === "answer" &&
        ["verified", "verified_numeric"].includes(r.benchmarkVerdict),
    );
    const proven = (r) => r.trace?.summary.status === "valid";
    lines.push(
      "| " +
        [
          mode,
          math.length,
          passed.length,
          math.filter(proven).length,
          passed.filter(coveredPass).length,
          passed.filter((r) => category(r) === "solvedUnchecked").length,
          passed.filter((r) => r.trace?.summary.status === "refuted").length,
          math.filter((r) => category(r) === "certifiedUngraded").length,
          math.filter(underdeterminedByStatement).length,
        ].join(" | ") +
        " |",
    );
  }
  lines.push("");
  for (const mode of modes) {
    lines.push(
      "## " + mode,
      "",
      "| Family | Cases | Pass, certified | Pass, unchecked | Wrong¹ | Unsupported | Incomplete answer | Unverified | No answer | Not yet attempted | Certified without verdict | Underdetermined by statement |",
      "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    );
    for (const [family, size] of Object.entries(families).filter(
      ([name]) => !name.startsWith("A_"),
    )) {
      const counts = Object.fromEntries(categories.map((k) => [k, 0]));
      counts.notRun = size;
      for (const row of rows.filter(
        (r) => r.mode === mode && r.family === family,
      )) {
        counts.notRun--;
        counts[category(row)]++;
      }
      lines.push(
        "| " +
          [family, size, ...categories.map((k) => counts[k])].join(" | ") +
          " |",
      );
    }
    lines.push(
      "",
      "| Interface family | Paths | JS timings recorded | Failed timing | Inapplicable | Not yet attempted |",
      "| --- | ---: | ---: | ---: | ---: | ---: |",
    );
    for (const family of ["A_ffi", "A_interfaces"]) {
      const subset = rows.filter((r) => r.mode === mode && r.family === family);
      const measured = subset.filter((r) => r.interfaceTiming).length;
      const inapplicable = subset.filter(
        (r) => r.outcome === "inapplicable",
      ).length;
      lines.push(
        "| " +
          [
            family,
            families[family],
            measured,
            subset.length - measured - inapplicable,
            inapplicable,
            families[family] - subset.length,
          ].join(" | ") +
          " |",
      );
    }
    lines.push("");
  }
  const timings = rows.filter(
    (r) => r.family === "A_interfaces" && r.interfaceTiming,
  );
  if (timings.length) {
    lines.push(
      "## JavaScript interface timings",
      "",
      "Microseconds per expansion, first call / median of nine subsequent calls in the same process. Text paths include parsing. Object paths receive a prebuilt expression. Raw nanosecond samples and host information are in the comparison records.",
      "",
      "| Case | Input | Path | " + modes.join(" | ") + " |",
      "| --- | --- | --- | ---: | ---: | ---: |",
    );
    for (const index of [...new Set(timings.map((r) => r.index))].sort(
      (a, b) => a - b,
    )) {
      const row = timings.find((r) => r.index === index);
      const values = modes.map((mode) => {
        const sample = timings.find(
          (r) => r.index === index && r.mode === mode,
        )?.interfaceTiming;
        const us = (ns) => (ns === undefined ? "—" : (ns / 1000).toFixed(1));
        return us(sample?.nanoseconds) + " / " + us(sample?.warmMedianNs);
      });
      lines.push(
        "| " +
          [
            "A_interfaces" + index,
            "`" + row.input.interface.input + "`",
            row.input.interface.path,
            ...values,
          ].join(" | ") +
          " |",
      );
    }
    lines.push("");
  }
  lines.push(
    "## Workloads by domain",
    "",
    "Counts below are views of the family rows above. The D and E categories partition their executable cases. Each backend column gives two counts, pass with certification / not yet attempted.",
    "",
    "| Domain | Cases | Compute Engine | Kernel | Kernel with fallback |",
    "| --- | ---: | ---: | ---: | ---: |",
  );
  const domain = (label, ids) => {
    const group = new Set(ids);
    const counts = modes.map((mode) => {
      const measured = rows.filter(
        (row) => row.mode === mode && group.has(row.family + row.index),
      );
      const passed = measured.filter((row) => category(row) === "certified");
      return passed.length + " / " + (group.size - measured.length);
    });
    lines.push("| " + [label, ids.length, ...counts].join(" | ") + " |");
  };
  const range = (family, a, b) =>
    Array.from({ length: b - a + 1 }, (_, i) => family + (a + i));
  const groups = new Map();
  for (const c of coverage.cases) {
    const label = c.family + " · " + c.domain;
    if (!groups.has(label)) groups.set(label, []);
    groups.get(label).push(c.id);
  }
  for (const [label, ids] of groups) domain(label, ids);
  domain("ODE solves (D8, E63–E74)", odeCases);
  domain("PDE solves (transport and heat)", ["E75", "E76"]);
  domain("DAE solves", []);
  domain("Guarded real simplification", ["D22"]);
  domain("Integration catalogs (F and H)", [
    ...range("F", 1, families.F),
    ...range("H", 1, families.H),
  ]);
  lines.push(
    "",
    "G includes 32 standard and five hard-tier systems. A_ffi times native interfaces. Standalone DAE acceptance cases are tracked in the roadmap.",
    "",
  );
  lines.push(
    "¹ Wrong counts either a refuted mathematical claim or a failed benchmark check. The table below shows every valid domain certificate whose numerical benchmark did not pass.",
    "",
    "| Case | Mode | Certified relation | Benchmark verdict |",
    "| --- | --- | --- | --- |",
  );
  for (const row of rows.filter(
    (r) =>
      r.trace?.summary.status === "valid" &&
      !["verified", "verified_numeric"].includes(r.benchmarkVerdict),
  )) {
    lines.push(
      "| " +
        [
          row.family + row.index,
          row.mode,
          row.trace.steps[0].proposal.request.relation.kind,
          row.benchmarkVerdict,
        ].join(" | ") +
        " |",
    );
  }
  lines.push("");
  lines.push(
    "## Integration certificates by family",
    "",
    "Counts include all mathematically proven results in the stated real domain, for every benchmark verdict.",
    "",
    "| Family | Compute Engine | Kernel | Kernel with fallback |",
    "| --- | ---: | ---: | ---: |",
  );
  for (const family of ["F", "H"])
    lines.push(
      "| " +
        [
          family,
          ...modes.map(
            (m) =>
              rows.filter(
                (r) =>
                  r.family === family &&
                  r.mode === m &&
                  r.trace?.summary.status === "valid",
              ).length,
          ),
        ].join(" | ") +
        " |",
    );
  lines.push("");
  const unsupported = unsupportedClasses(rows);
  if (unsupported.length) {
    lines.push(
      "## Unsupported F/H integrands by class",
      "",
      "Special functions take precedence in mixed integrands, followed in order by circular functions, hyperbolic functions, inverse functions, exponentials and logarithms, then powers and rational functions. Only dependence on the integration variable counts. A primitive can involve functions from other classes.",
      "",
      "| Class | F | H | Total |",
      "| --- | ---: | ---: | ---: |",
    );
    for (const g of unsupported)
      lines.push("| " + [g.group, g.F, g.H, g.ids.length].join(" | ") + " |");
    lines.push(
      "| **Total** | " +
        ["F", "H"]
          .map((f) => unsupported.reduce((n, g) => n + g[f], 0))
          .join(" | ") +
        " | " +
        unsupported.reduce((n, g) => n + g.ids.length, 0) +
        " |",
      "",
      "List every case in each class with `node benchmarks/integration-priorities.mjs --unsupported`.",
      "",
    );
  }
  const limits = new Map();
  for (const r of rows) {
    if (r.family !== "G" || r.mode !== "kernel" || r.outcome === "answer")
      continue;
    const label =
      r.outcome === "timeout" ? "Wall-clock limit" : (r.reason ?? r.outcome);
    const ids = limits.get(label) ?? [];
    ids.push("G" + r.index);
    limits.set(label, ids);
  }
  if (limits.size) {
    lines.push(
      "## Unsolved Gröbner systems",
      "",
      "| Recorded limit | Cases | Workload indices |",
      "| --- | ---: | --- |",
    );
    for (const [label, ids] of [...limits].sort(
      (a, b) => b[1].length - a[1].length,
    ))
      lines.push("| " + [label, ids.length, ids.join(", ")].join(" | ") + " |");
    lines.push("");
  }
  const priorities = rankedIntegrals(rows);
  if (priorities.length) {
    lines.push(
      "## Most frequent F/H input forms awaiting a kernel certificate",
      "",
      "Groups count measured inputs with the same operator structure after replacing constant subexpressions and sorting sums and products. Each row shows one original expression. Individual exponents, coefficient dependencies, domains and guards must be checked for each input.",
      "",
      "| Example input | F | H | Pass, unchecked | Indices |",
      "| --- | ---: | ---: | ---: | --- |",
    );
    for (const group of priorities.slice(0, 8))
      lines.push(
        "| `" +
          group.example.replaceAll("|", "\\|").replaceAll("`", "") +
          "` | " +
          [group.F, group.H, group.passesUnchecked, group.ids.join(", ")].join(
            " | ",
          ) +
          " |",
      );
    lines.push(
      "",
      "Run `node benchmarks/integration-priorities.mjs` to list all groups and indices offline.",
      "",
    );
  }
  const missing = new Map();
  for (const row of rows.filter((r) => r.stage === "input-adapter")) {
    const reason = row.reason,
      cases = missing.get(reason) ?? new Set();
    cases.add(row.family + row.index);
    missing.set(reason, cases);
  }
  if (missing.size) {
    lines.push(
      "## Inputs unavailable to every backend",
      "",
      "These indices are included in each mode's unsupported column. Conversion stopped before an engine call.",
      "",
      "| Translator diagnostic | Cases | Indices |",
      "| --- | ---: | --- |",
    );
    for (const [reason, cases] of missing)
      lines.push(
        "| " +
          reason.replaceAll("|", "\\|") +
          " | " +
          cases.size +
          " | " +
          [...cases].join(", ") +
          " |",
      );
    lines.push("");
  }
  return lines.join("\n");
}
if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const path = new URL("./results/comparison.jsonl", import.meta.url);
  const rows = readFileSync(path, "utf8")
    .split(/\r?\n/)
    .filter(Boolean)
    .map((s) => JSON.parse(s));
  writeFileSync(new URL("./SCOREBOARD.md", import.meta.url), render(rows));
}
