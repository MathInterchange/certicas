"""Put supplemental observations beside the declared domains, without changing grades."""

import argparse
import csv
import json
from pathlib import Path
from runpy import run_path
from flint import acb, arb
from wave_transport import compile_expr

here = Path(__file__).parent
results = here / "results"
check = run_path(str(here / "stencil-domains.py"))["check"]


def rows(name):
    with (results / name).open() as f:
        yield from map(json.loads, f)


records = {
    r["family"] + str(r["index"]): r
    for r in rows("comparison.jsonl")
    if r["mode"] == "kernel"
}
continued = {r["binding"]: r["trace"] for r in rows("primitive-continuations.jsonl")}
stencils = {
    r["case"]: r
    for r in csv.DictReader(
        (results / "integration-stencils.tsv").open(), delimiter="\t"
    )
}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--additions",
    action="store_true",
    help="audit the supplemental cohort generated with --additions-at",
)
args = parser.parse_args()
observations = "branch-additions.jsonl" if args.additions else "branch-probes.jsonl"
report = "branch-additions-report.tsv" if args.additions else "branch-domain-report.tsv"
with (results / report).open("w") as f:
    out = csv.writer(f, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "case",
            "reference limitation",
            "diagnostic",
            "scope",
            "principal source comparison",
            "directions",
        ]
    )
    for r in rows(observations):
        row = records[r["case"]]
        counts = {}
        assert (
            r["binding"]
            == row["trace"]["steps"][-1]["assessment"]["evidence"]["binding"]
        )
        for p in r["probes"]:
            z = acb(
                arb(float(p["x"]), arb("0.000011")),
                0 if float(p["y"]) == 0 else arb(float(p["y"]), arb("0.000011")),
            )
            box = [("diagnostic", z)]
            scope = check(row, stencils[r["case"]], box)
            if scope != "covered" and r["binding"] in continued:
                scope = check(
                    {"trace": continued[r["binding"]]}, stencils[r["case"]], box
                )
            principal = "not compared"
            if p["status"] == "mismatch":
                params = {
                    k: float(v)
                    for k, v in (pair.split("=") for pair in r["parameters"].split(","))
                }
                try:
                    value = compile_expr(row["input"], params)(
                        acb(float(p["x"]), float(p["y"]))
                    )
                    if not value.is_finite():
                        raise ValueError("nonfinite")
                    derivative = complex(
                        p["values"][2].replace("im", "j").replace(" ", "")
                    )
                    upper = complex(value)
                    principal = (
                        "derivative agrees with principal source"
                        if abs(upper - derivative)
                        <= 2e-6 * max(abs(upper), abs(derivative)) + 2e-9
                        else "derivative differs from principal source"
                    )
                except (KeyError, ValueError, TypeError):
                    principal = "principal source unavailable"
            key = (
                p["status"],
                "on checked chart" if scope == "covered" else scope,
                principal,
            )
            counts[key] = counts.get(key, 0) + 1
        for (status, scope, principal), n in counts.items():
            out.writerow([r["case"], r["reference"], status, scope, principal, n])
        if not counts:
            out.writerow(
                [
                    r["case"],
                    r["reference"],
                    r["error"],
                    "no observation",
                    "not compared",
                    0,
                ]
            )
