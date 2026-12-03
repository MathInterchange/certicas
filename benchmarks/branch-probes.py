"""Reproduce the supplemental two-sided probes for every ungraded F/H answer."""

import csv
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

here = Path(__file__).resolve().parent
results = here / "results"
stencils = {
    r["case"]: r
    for r in csv.DictReader(
        (results / "integration-stencils.tsv").open(), delimiter="\t"
    )
}


# Retain the originally requested cohort as the main scoreboard gains proposals.
def ungraded_at(revision):
    snapshot = subprocess.check_output(
        ["git", "show", f"{revision}:benchmarks/results/comparison.jsonl"],
        cwd=here,
        text=True,
    )
    return [
        r
        for line in snapshot.splitlines()
        if (r := json.loads(line))["mode"] == "kernel"
        and r["family"] in ("F", "H")
        and r["benchmarkVerdict"] == "unverified"
    ]


rows = ungraded_at("749ad7a147ec18d380ef101a69bbeeedf2d6088f")
checkout = Path(os.environ["BENCHMARK_CHECKOUT"])


def probe(row):
    case = row["family"] + str(row["index"])
    s = stencils[case]
    evidence = row["benchmarkEvidence"]
    reason = (
        "reference excludes closed-form grading"
        if "no closed form" in s["reference_notes"]
        else "insufficient real reference points"
        if int(s["real_stencils"]) < 4
        else "candidate evaluation incomplete"
    )
    record = dict(
        case=case,
        pin=row["pin"],
        binding=row["trace"]["steps"][-1]["assessment"]["evidence"]["binding"],
        reference=reason,
        parameters=s["parameters"],
        probes=[],
    )
    if not evidence.get("candidate"):
        return dict(record, error="No serializable candidate")
    try:
        process = subprocess.run(
            [
                os.environ["JULIA_BIN"],
                "--startup-file=no",
                "--project=" + str(checkout / "envs/subprocess"),
                str(here / "reference-integral.jl"),
                str(checkout),
                row["pin"],
                str(row["index"]),
                evidence["candidate"],
                row["family"],
                evidence["source"],
                "",
                "integrate",
                "--branch-probes",
                s["parameters"],
            ],
            capture_output=True,
            text=True,
            timeout=120,
            check=True,
        )
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as err:
        return dict(record, error=str(type(err).__name__))
    for line in process.stdout.splitlines():
        x, y, direction, status, *values = line.split("\t")
        record["probes"].append(
            dict(x=x, y=y, direction=direction, status=status, values=values)
        )
    if len(record["probes"]) != 10:
        raise ValueError(f"{case}: incomplete diagnostic output")
    return record


def record_cut_sides():
    with (results / "branch-domain-report.tsv").open() as stream:
        cases = {
            r["case"]
            for r in csv.DictReader(stream, delimiter="\t")
            if r["scope"] == "on checked chart" and r["diagnostic"] == "mismatch"
        }
    inputs = []
    for row in rows:
        case = row["family"] + str(row["index"])
        if case in cases:
            inputs.append(
                "\t".join(
                    (
                        case,
                        row["benchmarkEvidence"]["source"],
                        stencils[case]["parameters"],
                    )
                )
            )
    with (results / "branch-cut-sides.tsv").open("w") as out:
        subprocess.run(
            [
                os.environ["JULIA_BIN"],
                "--startup-file=no",
                "--project=" + str(checkout / "envs/subprocess"),
                str(here / "branch-cut-sides.jl"),
                str(checkout),
                rows[0]["pin"],
            ],
            input="\n".join(inputs),
            text=True,
            stdout=out,
            check=True,
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--cut-sides", action="store_true")
    mode.add_argument(
        "--additions-at",
        metavar="COMMIT",
        help="probe additions to the original cohort",
    )
    args = parser.parse_args()
    if args.cut_sides:
        record_cut_sides()
    else:
        selected, output = rows, results / "branch-probes.jsonl"
        if args.additions_at:
            original = {(r["family"], r["index"]) for r in rows}
            selected = [
                r
                for r in ungraded_at(args.additions_at)
                if (r["family"], r["index"]) not in original
            ]
            output = results / "branch-additions.jsonl"
        with ThreadPoolExecutor(max_workers=3) as pool:
            records = list(pool.map(probe, selected))
        output.write_text(
            "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in records)
        )
