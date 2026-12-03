"""Generate planning estimates for the current unsupported kernel rows from the pinned catalogs."""

import argparse
import csv
import io
import json
import os
import re
import subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--check", action="store_true")
args = parser.parse_args()
rows = []
pins = set()
with (here / "results/comparison.jsonl").open() as comparison:
    for line in comparison:
        row = json.loads(line)
        pins.add(row["pin"])
        if row["mode"] == "kernel" and row["outcome"] == "unsupported":
            rows.append(row)
(pin,) = pins


def source(path):
    return subprocess.check_output(
        ["git", "-C", os.environ["BENCHMARK_CHECKOUT"], "show", f"{pin}:{path}"],
        text=True,
    )


def tab(text):
    return csv.DictReader(
        (l for l in text.splitlines() if not l.startswith("#")), delimiter="\t"
    )


fs = {r["id"]: r for r in tab(source("F_integration/sample.tsv"))}


def groebner_names():
    result = []
    for path, fields, count in [("inputs.jl", 2, 16), ("hard_inputs.jl", 1, 5)]:
        names = re.findall(
            r'\(name = "([a-z0-9]+)", vars = ', source("G_groebner/" + path)
        )
        assert len(names) == count
        result.extend(name for name in names for _ in range(fields))
    return result


systems = groebner_names()
hs = {r["id"]: r for r in tab(source("H_osr/rules.tsv"))}
ss = {
    r["case"]: r for r in tab((here / "results/integration-stencils.tsv").read_text())
}
group = {}
for line in subprocess.check_output(
    ["node", here / "integration-priorities.mjs", "--unsupported"], text=True
).splitlines():
    _, _, name, ids = line.split("\t")
    group.update(dict.fromkeys(ids.split(), name))

# The groups identify proposed implementation work. The original source column
# distinguishes individual powers, degrees, weights and nested arguments.
structure = {}


def assign(label, ids):
    for i in ids.split():
        if i in structure:
            raise AssertionError(i)
        structure[i] = label


for name, key in [
    ("radical-inventory.tsv", "structure_at_534196c"),
    ("exp-log-inventory.tsv", "structure_at_5be83e0"),
]:
    for v in tab((here / "results" / name).read_text()):
        if v["case"] in group and group[v["case"]] in (
            "Algebraic radicals",
            "Exponential or logarithmic",
        ):
            assign(v[key], v["case"])
assign(
    "exponential of inverse angle times algebraic weight",
    "F451 F452 F453 F460 F461 F462 F474 F583 F584 F585 F593 F594 F604",
)
assign(
    "inverse angle times logarithm with monomial or polynomial weight",
    "F177 H361 H364 H365 H367 H369 H371 H390 H391 H392 H393 H394 H395",
)
assign(
    "inverse of translated or scaled monomial",
    "F436 F437 F439 F573 F575 F576 H279 H280 H353 H354 H389 H404 H405",
)
assign("inverse hyperbolic tangent of translated exponential", "H426 H427 H428 H429")
assign("inverse angle with second radical", "F438 F454 F457 F458")
assign("inverse angle with complex algebraic factors", "F445 F558")
assign(
    "powers of binomials in common monomial coordinate",
    "F70 F86 H26 H38 H40 H77 H144 H159 H165 H186 H225 H241 H264",
)
assign(
    "quadratic or biquadratic factor with arbitrary order or monomial weight",
    "F107 F124 F141 F144 F148 F149 F150 H71 H120 H125 H142 H181 H182 H468 H469 H530 H531 H532 H538 H542 H548 H549 H550",
)
assign("nested power of affine factors or radical coordinate", "F31 H157")
assign(
    "wave with logarithmic phase and monomial weight",
    "F412 F413 H105 H106 H138 H139 H218 H219 H318 H319 H446 H447 H509 H511",
)
assign("wave of quadratic logarithmic phase", "H522 H523 H524 H525")
assign(
    "exponential or Gaussian weight times affine wave powers",
    "F415 F417 F486 F513 H438 H439 H440 H441 H442 H443",
)
assign(
    "wave or inverse with a nested wave phase",
    "F456 F459 F522 F588 F590 F591 H284 H285 H357 H360 H396 H397 H452 H453 H506 H507 H508 H510",
)
assign(
    "complex rational or fractional power in a single angle",
    "F295 F298 F307 F308 F310 F311 F325 F328 F545",
)
assign("commensurate or distinct affine frequencies", "F400 F401 F402")
assign("wave of algebraic phase with algebraic weight", "F216 F478 H67 H456 H457")
assign("logarithmic or algebraic wave amplitude", "F12 F476 F528 F551 F552")
assign("formal function or derivative, chain or product rule", "F607 F608 F609")
assign("Gaussian/error function with algebraic weight", "F610 F611 F612")
assign(
    "oscillatory or exponential integral with external weight", "F614 F617 F621 F622"
)
assign("polygamma or polylogarithmic product", "F629 F632 F633")

elementary = set(
    "log ln sqrt exp cos sin tan cot sec csc sinh cosh tanh coth sech csch arctan arccot arcsin arccos arctanh arccoth arcsinh arccosh arccsc arcsec atan acot asin acos atanh asinh abs".split()
)


# Disposition of the literal reference normal form; an alternative representation may work.
def form(ref):
    heads = set(re.findall(r"\b([A-Za-z_][\w]*)\s*\(", ref))
    partial = heads & {"Unintegrable", "CannotIntegrate", "osr_int"}
    named = heads - elementary - partial - {"g", "f", "Derivative"}
    gaps = set()
    for h in named:
        if h in {"EllipticF", "EllipticE", "HypergeometricPFQ", "RootSum"}:
            continue
        elif h == "Psi":
            orders = re.findall(r"\bPsi\(([^,]+),", ref)
            if any(not k.strip().isdigit() or int(k.strip()) > 256 for k in orders):
                gaps.add("symbolic or unsupported polygamma order")
        elif h == "polylog":
            for k in re.findall(r"\bpolylog\(([^,]+),", ref):
                if not k.strip().isdigit() or not 1 <= int(k) <= 258:
                    gaps.add("polylog order " + k.strip())
        elif h == "hypergeom":
            layouts = re.findall(r"hypergeom\(\s*\[([^\]]*)\]\s*,\s*\[([^\]]*)\]", ref)
            if not layouts or any(
                (len(a.split(",")), len(b.split(","))) not in {(1, 1), (2, 1)}
                for a, b in layouts
            ):
                gaps.add("generalized hypergeometric order")
        elif h not in {
            "Ei",
            "Li",
            "Ci",
            "Si",
            "erf",
            "erfc",
            "erfi",
            "GAMMA",
            "FresnelS",
            "FresnelC",
            "Shi",
            "AppellF1",
        }:
            gaps.add(h)
    return heads, partial, named, gaps


near = set(
    "F8 F31 F38 F39 F70 F104 F105 F124 F141 F150 F162 F295 F298 F307 F310 F311 F325 F328 F401 F417 F452 F460 F545 F607 F609 F637 H26 H38 H40 H55 H71 H77 H89 H105 H106 H120 H125 H138 H139 H142 H144 H159 H165 H181 H182 H186 H218 H219 H225 H241 H250 H252 H264 H318 H319 H389 H438 H439 H446 H447 H530".split()
)
research = set(
    "F67 F400 F5 F33 F158 F159 F168 F413 F458 F459 F522 F608 F610 F611 F612 F614 F617 F621 F629 F639 H145 H146 H147 H148 H215 H216".split()
)


def grade(s):
    if "no closed form" in s["reference_notes"]:
        return "excluded"
    return "eligible" if int(s["real_stencils"]) >= 4 else "insufficient real stencils"


def rational_at_sample(expr, settings):
    """Recognize rational functions of x at the stated decimal assignments."""
    parameters = {
        k: Fraction(v) for k, v in (p.split("=") for p in settings.split(",") if p)
    }

    def fixed(f):
        if isinstance(f, (int, float)):
            return Fraction(str(f))
        if isinstance(f, str):
            return parameters.get(f)
        op, *args = f
        values = [fixed(t) for t in args]
        if any(v is None for v in values):
            return None
        a = values[0]
        if op == "Negate":
            return -a
        if len(values) != 2:
            return None
        b = values[1]
        if op == "Add":
            return a + b
        if op == "Subtract":
            return a - b
        if op == "Multiply":
            return a * b
        if op == "Divide" and b:
            return a / b
        if op == "Power" and b.denominator == 1 and abs(b) <= 12 and (a or b > 0):
            return a ** int(b)
        return None

    def has_x(f):
        return f == "x" if not isinstance(f, list) else any(has_x(v) for v in f[1:])

    def rational(f):
        if not has_x(f) or f == "x":
            return True
        op, *args = f
        if op in {"Negate", "Add", "Subtract", "Multiply", "Divide"}:
            return all(rational(v) for v in args)
        if op == "Power" and len(args) == 2:
            k = fixed(args[1])
            return k is not None and k.denominator == 1 and rational(args[0])
        return False

    return rational(expr)


jobs = {
    "Inverse circular or hyperbolic": "substitute the inverse angle or split its logarithms and certify the principal branch",
    "Parameter powers": "reduce common monomials; split resonant exponents and the components of each powered base",
    "Algebraic radicals": "rationalize the curve or reduce its algebraic differential; track sheets at real roots",
    "Exponential or logarithmic": "reduce the exponential/logarithmic differential field and check the literal log branches",
    "Hyperbolic": "reduce the phase and its exponential coordinate, including coincident exponents",
    "Circular trigonometric": "reduce phases, resonances and fractional wave powers on each component",
    "Special or unspecified functions": "derive and check a function recurrence or a formal chain rule on the named input",
}
out = io.StringIO()
writer = csv.writer(out, delimiter="\t", lineterminator="\n")
writer.writerow(
    [
        "case",
        "group",
        "structure",
        "source_or_system",
        "elementary_status",
        "basis_and_scope",
        "reference_special_functions",
        "missing_reference_capability",
        "effort",
        "grade_eligibility",
        "usable_real_stencils",
        "work_or_obstruction",
    ]
)
modular = {}
for line in (here / "results/modular-trials.jsonl").read_text().splitlines():
    trial = json.loads(line)
    modular.setdefault(trial["id"], []).append(trial)
last_trials = {}
for path in ("permuted-bases", "forward-f4", "row-denominator-trial", "elimination-charts",
             "structural-quotients", "eco-elimination", "eco-interpolation-cost", "eco-order-trial", "graded-trials", "eco-components"):
    for line in (here / "results" / (path + ".jsonl")).read_text().splitlines():
        trial = json.loads(line)
        last_trials.setdefault(trial["case"], []).append((path, trial))
counts = Counter()
for r in rows:
    f = r["family"]
    i = str(r["index"])
    k = f + i
    if f == "G":
        v = r["input"]
        field = "Q" if not v["characteristic"] else f"GF({v['characteristic']})"
        shape = f"{len(v['polynomials'])} generators; {len(v['variables'])} variables; {v['order']} over {field}"
        work = r.get("reason", "exact basis replay")
        if k in modular:
            trial = modular[k][-1]
            work += f"; {trial['method']} trial: {trial.get('stopReason', trial.get('stage'))}, {trial['elapsedMs'] / 1000:g} s"
        for name, trial in last_trials.get(k, []):
            outcome = trial.get("stop") or trial.get("stage") or trial.get("check")
            if name == "elimination-charts":
                name = ", ".join(trial["method"])
                if trial.get("basisRows"):
                    outcome = f"{trial['basisRows']} chart basis rows; {outcome}"
            if name == "structural-quotients":
                name = trial["method"]
                if "atDegree" in trial:
                    outcome += f" during degree {trial['atDegree']}"
                if witness := trial.get("positiveDimensionalFamily"):
                    outcome += f"; exact family of dimension at least {witness['independentParameters']}"
                if branches := trial.get("periodicBranches"):
                    outcome += f"; {len(branches)} exact periodic families of dimension {branches[0]['dimension']}"
                if "multipliers" in trial:
                    outcome += f"; multiplier subgroup generated by {trial['multipliers']}"
                    if "fixedDimension" in trial:
                        outcome += f"; constrained quotient length {trial['fixedDimension']}"
                if "scaleFreeDimension" in trial:
                    outcome += f"; quotient length {trial['scaleFreeDimension']} with the scale eliminated"
                    if "graphColumns" in trial:
                        outcome += f"; graph interpolation reached column {trial['graphColumns']}"
                if "matrixSize" in trial:
                    outcome += f"; rational even summand length {trial['quotientLength']}, multiplication rank {trial['rank']}/{trial['matrixSize']}"
                if "reassembly" in trial:
                    outcome += f"; exact length-32 CRT projector, {trial['reassembly']['intersectionGenerators']} intersection generators, {trial['reassembly']['budget']} operations available for F4"
                if "slice" in trial:
                    sl = trial["slice"]
                    outcome += f"; target degree {sl['requestedDegree']}, complete through {sl['completeDegree']}, {sl['rows']} relations, rank {sl['rank']}"
                if checkpoint := trial.get("lift", {}).get("checkpoint"):
                    lift = trial["lift"]
                    bound = trial["guide"]["operations"] + lift["requiredThroughNextUpdate"]
                    outcome += f"; resumed {checkpoint['rows']} rows, {lift['resumedPivots']} degree-{lift['atDegree']} pivots, next update needs {bound} total operations"
            if name == "eco-elimination":
                outcome = f"{trial['points']} separated points; {trial['modularCoordinate']['stage']}"
            if name == "eco-interpolation-cost":
                outcome += f" at quotient column {trial['columns']} in degree {trial['degree']}"
            if name == "graded-trials":
                name = trial.get("pairSchedule") or trial.get("division") or trial["method"]
                if "atDegree" in trial:
                    outcome += f" during degree {trial['atDegree']} ({trial.get('rows', trial.get('rowsChecked', 0))} completed rows)"
                if axes := trial.get("invertedCoordinates"):
                    outcome += "; inverted " + ", ".join(axes)
                if "variableOrder" in trial:
                    outcome += f"; reversed variables, homogeneous guide degree {trial['guideDegree']}"
            if name == "eco-components":
                done = sum(c["dimension"] for c in trial["components"])
                outcome += f" after {len(trial['components'])} components covering dimension {done}"
                if "merges" in trial:
                    merged = max((m["left"]+m["right"] for m in trial["merges"] if "rows" in m), default=0)
                    outcome += f"; {trial['mergeOrder']} merge, largest completed quotient {merged}"
                if "maxBlockDimension" in trial:
                    outcome += f"; block cap {trial['maxBlockDimension']}, union stopped at column {trial['columns']}"
            work += f"; {name}: {outcome}, {trial['elapsedMs'] / 1000:g} s"
        if k in ("G17", "G18", "G33", "G34", "G35", "G36", "G37"):
            work += "; bounded research closed; final disposition in benchmarks/README.md#final-disposition-of-the-seven-gröbner-systems"
        if k in ("G15", "G29"):
            work += "; maintainer retained the 2048-bit budget"
        writer.writerow(
            [
                k,
                "Gröbner basis",
                shape,
                systems[int(i) - 1] + " over " + field,
                "not applicable",
                "polynomial ideal",
                "not applicable",
                "not applicable",
                "research",
                "eligible",
                "n/a",
                work,
            ]
        )
        counts["G", "research", "eligible"] += 1
        continue
    if k == "F608":
        original = r["fixture"]["original"]
        assert original == fs[i]["integrand"] == "cos(a+b*x)*Derivative(-2)(f)(x)"
        writer.writerow([k, "Underdetermined by statement", structure[k], original,
                         "not applicable", "F_integration/sample.tsv#608; maintainer decision 2026-12-03",
                         "none explicit", "two initial conditions unspecified", "underdetermined by statement",
                         "excluded", ss[k]["real_stencils"],
                         "For f=0, both y=0 and y=x+1 satisfy y''=0. At a=0, b=1 the integrands differ by (x+1)cos(x)."])
        continue
    v = fs[i] if f == "F" else hs[r["fixture"]["rule"]]
    ref = v["reference" if f == "F" else "result"]
    heads, partial, named, gaps = form(ref)
    loc = "F_integration/sample.tsv#" + i if f == "F" else "H_osr/rules.tsv#" + v["id"]
    source_note = "pinned closed form on its regular parameter domain"
    status = (
        "known elementary"
        if not partial and not named and not (heads & {"Derivative", "f", "g"})
        else "undecided"
    )
    if partial:
        source_note = "reference reduction retains " + ",".join(sorted(partial))
    elif named:
        source_note = "named reference form; minimality undecided"
    elif heads & {"f", "g", "Derivative"}:
        source_note = "formula relative to unspecified input functions"
    if f == "H":
        domains = [name for name in ("real", "complex") if v[name] == "proved"]
        if status == "known elementary" and not domains:
            status = "undecided"
            source_note = "catalog elementary candidate without a domain proof"
        source_note += f"; catalog real={v['real']}, complex={v['complex']}, guards={v['conditions']}"
    if k == "F62":
        status = "proven non-elementary"
        source_note = "dx/y on y²=−(1+x²)(2+x²) is a nonzero holomorphic differential on a smooth genus-one curve; Rosenlicht 1968, Liouville theorem"
    if k == "F9":
        status = "proven non-elementary"
        source_note = "elementary remainder plus li(x); t=log(x) gives exp(t)/t; R'+R=1/t impossible by pole order at zero (Rosenlicht, Pacific J. Math. 24 (1968), Liouville’s theorem)"
    if status == "undecided" and rational_at_sample(r["input"], ss[k]["parameters"]):
        source_note += "; rational in x at the pinned parameter values (elementary there on regular components)"
    g = group[k]
    shape = structure[k]
    effort = (
        "short"
        if k in near
        else "research"
        if k in research or gaps or (partial and f == "F")
        else "medium"
    )
    gap = (
        ", ".join(sorted(gaps))
        if gaps
        else ("undetermined: incomplete reference" if partial else "none identified")
    )
    eligibility = grade(ss[k])
    work = jobs[g]
    if k == "F629":
        work = "Two integrations by parts leave b²/2 times the integral of polygamma(3,a+b*x)/x; no certified terminal reduction for general b. The b=0 specialization is elementary."
    if gaps:
        work += "; literal form needs " + ", ".join(sorted(gaps))
    writer.writerow(
        [
            k,
            g,
            shape,
            r["fixture"]["original"],
            status,
            loc + "; " + source_note,
            ",".join(sorted(named)) or "none explicit",
            gap,
            effort,
            eligibility,
            ss[k]["real_stencils"],
            work,
        ]
    )
    counts[f, effort, eligibility] += 1
path = here / "results/coverage-ceiling.tsv"
if args.check:
    if path.read_text() != out.getvalue():
        raise SystemExit("ceiling inventory differs")
else:
    path.write_text(out.getvalue())
print(dict(sorted(counts.items())))

# Keep the plan and the case inventory on the same measurement.
roadmap = here.parent / "ROADMAP.md"
text = roadmap.read_text()
begin = "<!-- coverage tiers -->"
end = "<!-- end coverage tiers -->"
score = (here / "SCOREBOARD.md").read_text()
match = re.search(r"^\| kernel \| (\d+) \| \d+ \| \d+ \| (\d+)", score, re.M)
total, certified = map(int, match.groups())
table = list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))
eligible = Counter(r["effort"] for r in table if r["grade_eligibility"] == "eligible")
effort = Counter(r["effort"] for r in table)
groups = Counter(r["group"] for r in table)
underdetermined = groups.pop("Underdetermined by statement", 0)
G = groups.pop("Gröbner basis", 0)
reserved = sum(
    r["grade_eligibility"] == "eligible"
    and r["effort"] in {"short", "medium"}
    and (
        r["elementary_status"] == "proven non-elementary"
        or r["missing_reference_capability"]
        not in {
            "none identified",
            "undetermined: incomplete reference",
            "not applicable",
        }
    )
    for r in table
)
integral_count = sum(groups.values())
integral_label = "integral" if integral_count == 1 else "integrals"
lines = [
    begin,
    "",
    f"The kernel has **{certified:,} certified passes on {total:,} mathematical workloads**. The [case inventory](benchmarks/results/coverage-ceiling.tsv) contains {integral_count} unsupported {integral_label}, {G} unsupported Gröbner systems and {underdetermined} workload underdetermined by statement. Each row gives the structural class, regular-domain elementarity evidence, literal reference capabilities, estimated effort and grading eligibility.",
    "",
    "| Estimated work per shared method | Unsupported cases | Eligible for a benchmark pass |",
    "| --- | ---: | ---: |",
]
for k, label in [
    ("short", "Existing method, roughly 1–3 engineering days"),
    ("medium", "New reduction and checker, roughly 1–2 weeks"),
    ("research", "Algorithm or certificate research, open-ended"),
]:
    lines.append(f"| {label} | {effort[k]} | {eligible[k]} |")
near_total = certified + eligible["short"]
medium_total = near_total + eligible["medium"]
reservation = (
    "One projected addition falls outside the approved implementation scope."
    if reserved == 1
    else f"{reserved} projected additions await a decision on non-elementary results or missing special-function capabilities."
    if reserved
    else "Every projected addition is within the approved scope."
)
projection = (
    f"The remaining short items project to **{near_total:,}** passes. Adding every gradeable intermediate item projects to **{medium_total:,}**. {reservation} Estimates apply per shared method."
    if effort["short"] or effort["medium"]
    else "The short and intermediate cohorts are complete. The remaining unsupported systems require research."
)
lines += [
    "",
    f"The original milestones were 1,217 and 1,260. {projection}",
    "",
    f"The frozen grader admits at most **1,281** passes, leaving a gap of **{1281 - certified}**. F/H have 189 inputs with fewer than four real source stencils and 47 explicit exclusions. D2 has an infinite solution set and J4 exceeds the degree limit. F349 already belongs to the 189 and keeps its recorded wrong verdict. Mathematical receipts can still cover these cases. [Extra diagnostic points](benchmarks/README.md#suggested-diagnostic-points-for-unverified-results)",
    "",
    ("Remaining integrals by group: " + ", ".join(f"{g.lower()} ({v})" for g, v in groups.most_common()) + ". " if groups else "")
    + "G15 and G29 retain the 2,048-bit budget.",
    "",
    end,
]
a = text.index(begin)
b = text.index(end, a) + len(end)
updated = text[:a] + "\n".join(lines) + text[b:]
if args.check:
    if updated != text:
        raise SystemExit("roadmap tier summary differs")
else:
    roadmap.write_text(updated)
