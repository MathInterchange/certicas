// Graded Buchberger with one cached normal form per monomial in a degree
// batch, and a spanning forest of critical pairs at each common multiple.
import { readFileSync } from "node:fs";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { SparsePolynomial, SparseRing } from "../cas/sparse.ts";
import {
  parseIdealPolynomial,
  printPolynomial,
  proposeBatchedBasis,
  standardMonomials,
} from "../cas/groebner.ts";

import { gradedBorder } from "../cas/graded-basis.ts";
const p = 1073741827n,
  budget = 24_000_000;
if (process.argv[1] === fileURLToPath(import.meta.url)) {
  if (process.argv.includes("--one")) {
    const {
        input,
        id,
        affine,
        guided,
        direct,
        hilbert,
        torus,
        prime,
        reverse,
        cacheGuide,
        chart,
        meanWidth,
        localize,
        permute,
      } = JSON.parse(readFileSync(0, "utf8")),
      start = performance.now();
    const field = { ...input, characteristic: Number(p) };
    if (permute) field.variables = [...field.variables].reverse();
    const result = {
      case: id,
      method:
        (affine ? "affine" : "highest homogeneous forms") +
        ", graded border with cached monomial reductions",
      prime: Number(p),
      termBudget: budget,
    };
    if (permute) result.variableOrder = field.variables;
    try {
      const polys = input.polynomials
        .map((s) => parseIdealPolynomial(field, s))
        .filter((f) => f.terms.length);
      let guide,
        equations = polys;
      result.division = direct
        ? "whole polynomial"
        : "cached monomial normal forms";
      result.hilbertPrediction = Boolean(hilbert);
      result.meanWidth = Boolean(meanWidth);
      result.reverseMultiples = Boolean(reverse);
      let spent = 0;
      if (torus) {
        if (!["G17", "G18", "G33", "G34"].includes(id))
          throw Error("Expected a cyclic unit-product system");
        const depth = Number(torus);
        const plan = {};
        const prefix = gradedBorder(
          polys.slice(0, -1),
          p,
          false,
          budget,
          plan,
          undefined,
          undefined,
          { wholePolynomial: direct, lastDegree: depth },
        );
        spent = plan.operations ?? 0;
        result.prefixDegree = depth;
        result.prefixOperations = spent;
        // Every coordinate is a unit. Remove a common monomial, then apply
        // cyclic permutations, which preserve the source equations.
        const newRows = new Map();
        for (const f of prefix.basis) {
          const content = input.variables.map((_, j) =>
            Math.min(...f.terms.map(([e]) => e[j])),
          );
          if (!content.some((v) => v > 0)) continue;
          for (let offset = 0; offset < content.length; offset++) {
            const row = new SparsePolynomial(
              f.ring,
              f.terms.map(([e, c]) => {
                const m = e.map((v, i) => v - content[i]);
                return [[...m.slice(offset), ...m.slice(0, offset)], c];
              }),
            );
            newRows.set(printPolynomial(row), row);
          }
        }
        equations = [...polys, ...newRows.values()];
        result.additionalEquations = newRows.size;
        result.method =
          "divide homogeneous prefix rows by unit monomials and close under cyclic rotation";
        if (!newRows.size)
          throw RangeError(
            "No row with nonconstant monomial content in the prefix",
          );
      }
      if (chart) {
        if (!torus)
          throw Error("A cyclic prefix is required for the projective chart");
        const vars = input.variables.slice(0, -1),
          ring = new SparseRing(vars, input.order);
        const extra = equations
          .slice(polys.length)
          .sort((a, b) => a.terms.length - b.terms.length)
          .slice(0, Number(chart));
        const chartPolys = [...polys.slice(0, -1), ...extra].map(
          (f) =>
            new SparsePolynomial(
              ring,
              f.terms.map(([e, c]) => [e.slice(0, -1), c]),
            ),
        );
        const source = {
          ...field,
          variables: vars,
          polynomials: chartPolys.map(printPolynomial),
        };
        // A degree-d restriction to an affine line vanishes identically
        // over F_p if it vanishes at d+1 distinct field elements.
        let tested = 0;
        outer: for (let i = 1; i < vars.length - 1; i++)
          for (let j = i + 2; j < vars.length - 1; j++) {
            tested++;
            const vanishes = chartPolys.every((f) => {
              const surviving = f.terms.filter(([e]) =>
                e.every((k, h) => !k || h === i || h === j),
              );
              const degree = Math.max(
                0,
                ...surviving.map(([e]) => e[i] + e[j]),
              );
              return Array.from({ length: degree + 1 }, (_, t) =>
                BigInt(t),
              ).every((t) => {
                let v = 0n;
                for (const [e, [c]] of surviving) {
                  spent += 1 + e[i] + e[j];
                  if (spent > budget)
                    throw RangeError("chart restriction budget exhausted");
                  v =
                    (v + c * t ** BigInt(e[i]) * (-1n - t) ** BigInt(e[j])) % p;
                }
                return !v;
              });
            });
            if (vanishes) {
              result.zeroFaceLine = {
                parameter: vars[i],
                minusOneMinusParameter: vars[j],
                lastCoordinate: 1,
                remaining: 0,
              };
              break outer;
            }
          }
        result.zeroFaceLinesTested = tested;
        result.method +=
          "; set the last coordinate to one and reduce with sparse F4";
        if (localize) {
          const axes = localize.split(",").map(Number);
          if (
            new Set(axes).size !== axes.length ||
            vars.includes("chartInverse") ||
            axes.some((i) => !Number.isInteger(i) || i < 1 || i > vars.length)
          )
            throw Error("Invalid chart axis");
          source.variables = ["chartInverse", ...source.variables];
          source.polynomials.push(
            "chartInverse*" + axes.map((i) => vars[i - 1]).join("*") + " - 1",
          );
          result.invertedCoordinates = axes.map((i) => vars[i - 1]);
          result.method += "; invert selected chart coordinates";
        }
        result.chartEquations = source.polynomials.length;
        const candidate = proposeBatchedBasis(source, budget - spent, true);
        result.chartRows = candidate.basis.length;
        result.staircase = standardMonomials(
          source,
          candidate,
          2048,
        ).monomials.length;
        result.stage =
          "finite prime-field chart; scale extension and exact source membership pending";
      } else {
        if (guided) {
          guide = { rows: new Map(), lastDegree: 0 };
          const plan = {};
          result.method =
            "guided affine lift from productive homogeneous pairs";
          const guidePrime = BigInt(prime ?? p);
          result.guidePrime = Number(guidePrime);
          result.cachedGuide = Boolean(cacheGuide);
          const learning = prime
            ? input.polynomials.map((s) =>
                parseIdealPolynomial(
                  { ...field, characteristic: Number(guidePrime) },
                  s,
                ),
              )
            : equations;
          try {
            gradedBorder(
              learning,
              guidePrime,
              false,
              budget - spent,
              plan,
              guide,
              undefined,
              {
                wholePolynomial: direct && !cacheGuide,
                completeIntersection: hilbert,
                reverseMultiples: reverse,
                byMeanWidth: meanWidth,
              },
            );
          } finally {
            result.guideOperations = plan.operations;
            result.guideDegree = plan.atDegree;
            spent += plan.operations ?? 0;
          }
        }
        const { basis } = gradedBorder(
          equations,
          p,
          affine,
          budget - spent,
          result,
          undefined,
          guide,
          {
            wholePolynomial: direct,
            completeIntersection: !guided && hilbert,
            reverseMultiples: reverse,
            byMeanWidth: meanWidth,
            repivot: Boolean(prime),
          },
        );
        result.stage = "computed candidate over the trial prime";
        const lead = basis.map((f) => f.terms[0][0]);
        const unit = input.variables.map(() => 0),
          seen = new Set([unit.join(",")]),
          standard = [unit];
        for (const e of standard) {
          if (standard.length > 2048) break;
          for (let j = 0; j < e.length; j++) {
            const m = e.map((v, i) => v + Number(i === j)),
              key = m.join(",");
            if (seen.has(key)) continue;
            seen.add(key);
            if (!lead.some((l) => l.every((v, i) => v <= m[i])))
              standard.push(m);
          }
        }
        if (standard.length <= 2048) result.staircase = standard.length;
      }
    } catch (e) {
      if (!(e instanceof RangeError)) throw e;
      result.stop = e.message;
    }
    result.elapsedMs = Math.round(performance.now() - start);
    console.log(JSON.stringify(result));
  } else {
    const args = process.argv.slice(2),
      affine = args.includes("--affine"),
      wanted = args.filter((a) => /^G\d+$/.test(a));
    for (const l of readFileSync(
      new URL("./results/comparison.jsonl", import.meta.url),
      "utf8",
    ).split("\n")) {
      if (!l.includes('"family":"G"')) continue;
      const r = JSON.parse(l),
        id = "G" + r.index;
      if (r.family !== "G" || r.mode !== "kernel" || !wanted.includes(id))
        continue;
      const t = spawnSync(
        process.execPath,
        [fileURLToPath(import.meta.url), "--one"],
        {
          input: JSON.stringify({
            input: r.input,
            id,
            affine,
            guided: args.includes("--guided"),
            localize: args.find((a) => a.startsWith("--localize="))?.slice(11),
            permute: args.includes("--permute"),
            direct: args.includes("--direct"),
            hilbert: args.includes("--hilbert"),
            prime: args.find((a) => a.startsWith("--learn-prime="))?.slice(14),
            reverse: args.includes("--reverse"),
            cacheGuide: args.includes("--cache-guide"),
            meanWidth: args.includes("--mean-width"),
            chart: args.find((a) => a.startsWith("--chart="))?.slice(8),
            torus: args.find((a) => a.startsWith("--torus="))?.slice(8),
          }),
          encoding: "utf8",
          timeout: 120000,
          killSignal: "SIGKILL",
        },
      );
      if (t.error?.code === "ETIMEDOUT")
        console.log(
          JSON.stringify({
            case: id,
            affine,
            stop: "120-second wall limit",
            elapsedMs: 120000,
          }),
        );
      else if (t.error || t.status !== 0) throw t.error ?? Error(t.stderr);
      else process.stdout.write(t.stdout);
    }
  }
}
