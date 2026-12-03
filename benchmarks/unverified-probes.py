"""Regenerate the per-case diagnostic table from a committed comparison."""

import argparse, csv, json, html, re, subprocess
from pathlib import Path
from runpy import run_path
from flint import acb, arb
from primitive_tube import analytic
from derivative_diagnostic import derivative_diagnostic, diagnostic_jets
from wave_transport import compile_expr

here = Path(__file__).resolve().parent
options = argparse.ArgumentParser(description=__doc__)
options.add_argument(
    "--revision", help="commit containing the comparison and stencil inventory"
)
options.add_argument("--check", action="store_true", help="verify the committed README")
args = options.parse_args()
readme = here / "README.md"
start = "## Suggested diagnostic points for unverified results"

previous = re.search(r"Cohort at `([a-f0-9]+)`", readme.read_text().split(start)[-1])
revision = args.revision or (previous.group(1) if previous else "HEAD")
pin = subprocess.check_output(
    ["git", "rev-parse", "--short", revision + "^{commit}"], cwd=here, text=True
).strip()


def snapshot(name):
    return subprocess.check_output(
        ["git", "show", pin + ":benchmarks/results/" + name], cwd=here, text=True
    ).splitlines()


stencils = {
    s["case"]: s
    for s in csv.DictReader(snapshot("integration-stencils.tsv"), delimiter="\t")
}
check = run_path(str(here / "stencil-domains.py"))["check"]


def escaped(v):
    return html.escape(v).replace("|", "&#124;")


def domain(trace):
    context = trace["context"]
    var = next(v for v in context["variables"] if v["name"] == "x")
    field = {"R": "ℝ", "C": "ℂ"}[var["membership"]["arguments"][1]["name"]]
    guards = {p["expression"]["source"]["text"]: p["id"] for p in context["premises"]}
    if not guards:
        return field
    first = next(iter(guards.values()))
    label = {
        "regular-wave-chart": "regular wave component",
        "principal-inverse-chart": "principal inverse branch",
        "inverse-real-domain": "real inverse branch",
        "positive-log-argument": "positive logarithm argument",
        "regular-secant-chart": "regular secant component",
    }.get(first, "domain conditions")
    return (
        f"<details><summary>{field}, {label}</summary>"
        + " ∧ ".join("<code>" + escaped(g) + "</code>" for g in guards)
        + "</details>"
    )


def probe(r, s):
    params = dict(pair.split("=") for pair in s["parameters"].split(",") if pair)
    points = [
        0.5,
        1.0,
        0.125,
        -0.5,
        2.0,
        -2.0,
        0.0625,
        1.25,
        -1.0,
        3.0,
        -3.0,
        4.0,
        8.0,
        -4.0,
        0.015625,
        0.375,
        0.25,
        5.0,
        -8.0,
        -0.125,
    ]
    case = r["family"] + str(r["index"])
    seeds = {
        "F67": {"a":"1","b":"3","c":"1"},
        "F412": {"a":"0", "m":"1", "n":"1", "c":"1"},
        "F454": {"e":"-1", "d":"2"},
        "H479": {"t":"2"},
    }
    for i in ("H506", "H507", "H508", "H510"):
        seeds[i] = {"c":"0.25", "d":"0.125", "m":"2"}
    variants = ([seeds[case]] if case in seeds else []) + [{}] + [
        {k: v}
        for k, v in (
            ("a", "0"),
            ("c", "0.25"),
            ("b", "-1"),
            ("a", "2"),
            ("n", "2"),
            ("p", "2"),
            ("q", "2"),
            ("m", "1"),
            ("s", "1"),
            ("d", "-1"),
        )
        if k in r.get("parameters", [])
    ]
    for group in (
        {"a": "-1", "c": "-2", "b": "-0.2", "d": "-0.1"},
        {"b": "0.25", "d": "0.125"},
        {"p": "2", "q": "1", "m": "1", "s": "2", "n": "2"},
        {"s": "2.5", "b": "0.5"},
        {"a": "1", "b": "1", "c": "1", "d": "1"},
    ):
        changes = {k: v for k, v in group.items() if k in r.get("parameters", [])}
        if changes:
            variants.append(changes)
    fallback = None
    nonreal = None
    for changes in variants:
        p = {**params, **changes}
        local = {**s, "parameters": ",".join(k + "=" + v for k, v in p.items())}
        env = {k: acb(float(v)) for k, v in p.items()}
        for x in points:
            box = acb(arb(x, arb("0.000011")))
            try:
                if check(r, local, [("extra", box)]) != "covered":
                    continue
            except (ValueError, TypeError, KeyError, OverflowError, ZeroDivisionError):
                continue
            point = f"`{x:g}`" + (
                " with " + ", ".join(f"`{k}={v}`" for k, v in changes.items())
                if changes
                else ""
            )
            if fallback is None:
                fallback = (point + " (domain only)", x, p)
            try:
                try:
                    value = analytic(r["input"], {**env, "x": box})
                except (ValueError, KeyError):
                    value = compile_expr(
                        r["input"], {k: float(v) for k, v in p.items()}
                    )(box)
                if value.is_finite():
                    if value.imag.is_zero():
                        return point, x, p
                    if not value.imag.contains(0) and nonreal is None:
                        nonreal = (point + " (complex source value)", x, p)
            except (
                ValueError,
                AttributeError,
                IndexError,
                TypeError,
                KeyError,
                OverflowError,
                ZeroDivisionError,
            ):
                pass
    if nonreal or fallback:
        return nonreal or fallback
    raise ValueError(
        f"No diagnostic point in the recorded domain for {r['family']}{r['index']}"
    )


rows = [
    start,
    "",
    f"Cohort at `{pin}`. The three counts give usable real source stencils, paired source/candidate samples reported by the pinned grader, and the number required for a verdict. A dash means the grader supplied no sample list. Expand a domain cell to see the receipt's exact MathJSON conditions. Parameters use the pinned values except where a change is printed. Each suggested F/H point has its domain checked on a radius of 0.000011. A domain-only point can test the mathematical receipt even when the real source evaluator cannot grade it. The extra derivative column compares central differences at steps 2⁻¹⁸ and 2⁻¹⁹ with the original integrand. Both differences must agree with one another and the finer one with the source within 10⁻⁶(1+|f|). These local diagnostics do not affect either verdict.",
    "",
    "| Case | Certified domain | Source / compared / required | Grader limitation | Suggested extra point | Extra derivative |",
    "| --- | --- | ---: | --- | --- | --- |",
]
for line in snapshot("comparison.jsonl"):
    r = json.loads(line)
    if (r["mode"] != "kernel" or r.get("trace", {}).get("summary", {}).get("status") != "valid"
            or not (r["benchmarkVerdict"] == "unverified" or
                    r["benchmarkVerdict"] == "unsolved" and r.get("benchmarkEvidence", {}).get("note", "").startswith("reference has no closed form;"))):
        continue
    i = r["family"] + str(r["index"])
    assert r["trace"]["summary"]["status"] == "valid"
    if i == "D2":
        rows.append(
            "| D2 | ℝ | n/a | Infinite set in a finite-list grader | `x=π/3` belongs to the solution set | n/a |"
        )
        continue
    if i == "J4":
        rows.append(
            "| J4 | ℂ⁵ over ℚ | n/a | Separating polynomial degree 233, limit 96 | `(s,s,s,s,s)` for the real root of `40s³−11s+10=0` in (−1,0) | n/a |"
        )
        continue
    s = stencils[i]
    why = (
        "Closed forms excluded"
        if "no closed form" in s["reference_notes"]
        else "Too few real stencils"
        if int(s["real_stencils"]) < 4
        else "Candidate evaluation"
    )
    note = r.get("benchmarkEvidence", {}).get("note", "")
    sample_list = note.partition("samples=")
    paired = (
        str(len(re.findall(r"(?:^|,)\s*-?[0-9]+(?:\.[0-9]+)?:", sample_list[2])))
        if sample_list[1]
        else "—"
    )
    if i in {"F607", "F609"}:
        # The chosen f=exp and g=1+x have real derivatives of every integer
        # order everywhere. Discharge only the two named function premises.
        context = r["trace"]["context"]
        remaining = []
        for premise in context["premises"]:
            expr = json.loads(premise["expression"]["source"]["text"])
            if expr[0] != "RealDifferentiableThroughOrder":
                remaining.append(premise)
            else:
                assert expr[1] in (["f","x"], ["g","x"]) and expr[2] == "x"
                assert expr[3] in (1, ["Add",1,"m"])
        sample = {**r, "input": diagnostic_jets(r["input"]), "value": diagnostic_jets(r["value"]),
                  "trace": {**r["trace"], "context": {**context, "premises": remaining}}}
        local = {**s, "parameters": re.sub(r"(?<=,)m=[^,]+", "m=2", s["parameters"])}
        point, x, parameters = probe(sample, local)
        assert float(parameters["m"]) == 2
        point += " with f(x)=exp(x), g(x)=1+x, m=2"
        result = derivative_diagnostic(sample, x, parameters)
    else:
        point, x, parameters = probe(r, s)
        result = derivative_diagnostic(r, x, parameters)
    rows.append(
        f"| {i} | {domain(r['trace'])} | {s['real_stencils']} / {paired} / 4 | {why} | {point} | {result} |"
    )
end = "<!-- end unverified probes -->"
doc = readme.read_text()
text = "\n".join(rows) + "\n" + end
if start in doc:
    a = doc.index(start)
    b = doc.index(end, a) + len(end)
    doc = doc[:a] + text + doc[b:]
else:
    doc = doc.rstrip() + "\n\n" + text + "\n"
if args.check:
    if readme.read_text() != doc:
        raise SystemExit("unverified probe table differs")
else:
    readme.write_text(doc)
