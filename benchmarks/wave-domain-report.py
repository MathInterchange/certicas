"""List the component and the grading disposition of each original scoped wave."""

import csv
import json
from pathlib import Path
from flint import acb, arb, ctx
from wave_transport import WaveChart

results = Path(__file__).parent / "results"
ctx.prec = 160


def records(name):
    with (results / name).open() as f:
        yield from map(json.loads, f)


stencils = {
    r["case"]: r
    for r in csv.DictReader(
        (results / "integration-stencils.tsv").read_text().splitlines(), delimiter="\t"
    )
}
receipts = {
    r["case"]: r for r in records("stencil-domains.jsonl") if r["mode"] == "kernel"
}
cases = {
    r["id"]: r["group"]
    for r in records("wave-components.jsonl")
    if r["status"] == "proven"
}
report = results / "wave-domain-report.tsv"
pending = report.with_suffix(".tsv.tmp")
with pending.open("w") as out:
    table = csv.writer(out, delimiter="\t", lineterminator="\n")
    table.writerow(
        (
            "case",
            "group",
            "real points grouped by component (approximate anchor)",
            "complex stencil",
            "benchmark",
            "mathematical assessment",
            "graded domain",
            "disposition",
        )
    )
    for row in records("comparison.jsonl"):
        case = row["family"] + str(row["index"])
        if row["mode"] != "kernel" or case not in cases:
            continue
        point = stencils[case]
        grade = row["benchmarkVerdict"]
        if row.get("value", [None])[0] != "TaylorTransport":
            raise ValueError(f"{case} needs a fresh submission")
        _, phase, poles, branches, *_ = row["value"]
        params = {
            a: float(b)
            for a, b in (pair.split("=") for pair in point["parameters"].split(","))
        }
        chart = WaveChart(phase, poles, branches, params)
        axis = (
            WaveChart(phase, row["value"][8], ["List"], params)
            if len(row["value"]) == 9
            else chart
        )
        components = []
        for x in filter(None, point["abscissae"].split(",")):
            box = arb(float(x), arb("0.000011"))
            for group in components:
                try:
                    axis.anchor(group[1].union(box))
                except ValueError:
                    continue
                group[0].append(x)
                group[1] = group[1].union(box)
                break
            else:
                components.append([[x], box, float(axis.anchor(box))])
        real = (
            "; ".join(
                ",".join(xs) + " @ " + format(h, ".9g") for xs, _, h in components
            )
            or "none"
        )
        complex_scope = point["complex_point"]
        if complex_scope != "none":
            z = complex(complex_scope.replace(" ", "").replace("im", "j"))
            try:
                chart.covers(
                    acb(arb(z.real, arb("0.000011")), arb(z.imag, arb("0.000011")))
                )
            except ValueError as err:
                complex_scope += ": " + str(err)
            else:
                complex_scope += ": covered"
        proof = row["trace"]["steps"][-1]["assessment"]
        receipt = receipts.get(case, {})
        scope = (
            receipt["scope"]
            if receipt.get("binding") == proof["evidence"]["binding"]
            else "no passing grade"
        )
        if "reference marks no closed form" in point["reference_notes"]:
            reason = "reference excludes closed-form grading"
        elif int(point["real_stencils"]) < 4:
            reason = "fewer than four real stencils of the reference integrand"
        elif scope == "covered":
            reason = "component primitive passes all required stencils"
        else:
            reason = (
                row["benchmarkEvidence"]["note"]
                if scope == "no passing grade"
                else scope
            )
        table.writerow(
            (
                case,
                cases[case],
                real,
                complex_scope,
                grade,
                proof["status"],
                scope,
                reason,
            )
        )

pending.replace(report)
