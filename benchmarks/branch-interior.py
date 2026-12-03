"""Look for checkable interior samples when standard supplemental probes do not agree in scope."""

import csv, json
from pathlib import Path
from runpy import run_path
from flint import acb, arb, ctx
from primitive_tube import analytic
from wave_transport import TaylorTransport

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
stencils = {
    r["case"]: r
    for r in csv.DictReader(
        (results / "integration-stencils.tsv").open(), delimiter="\t"
    )
}
continued = {r["binding"]: r["trace"] for r in rows("primitive-continuations.jsonl")}
summary = list(
    csv.DictReader((results / "branch-domain-report.tsv").open(), delimiter="\t")
)
wanted = {r["case"] for r in summary} - {
    r["case"]
    for r in summary
    if r["diagnostic"] == "agrees" and r["scope"] == "on checked chart"
}
ctx.prec = 192
ctx.cap = 88
with (results / "branch-interior.tsv").open("w") as out:
    table = csv.writer(out, delimiter="\t", lineterminator="\n")
    table.writerow(
        [
            "case",
            "binding",
            "real coordinate",
            "imaginary coordinate",
            "direction",
            "status",
            "source",
            "derivative",
            "detail",
        ]
    )
    for case in sorted(wanted):
        r = records[case]
        s = stencils[case]
        binding = r["trace"]["steps"][0]["assessment"]["evidence"]["binding"]
        params = {
            k: acb(float(v))
            for k, v in (pair.split("=") for pair in s["parameters"].split(","))
        }
        transport = (
            TaylorTransport(r["value"], {k: float(v.real) for k, v in params.items()})
            if r["value"][0] == "TaylorTransport"
            else None
        )

        def at(z):
            return (
                acb(transport(z))
                if transport
                else analytic(r["value"], {**params, "x": z})
            )

        tested = 0
        reason = "no interior point in the search grid"
        for x in (-2.0, 2.0, 0.5, -0.5, 3.0, -3.0, 4.0, 8.0, 1.25, 0.125):
            for y in (0.0, 0.0625, -0.0625):
                box = [
                    ("diagnostic", acb(arb(x, 0.000011), arb(y, 0.000011) if y else 0))
                ]
                if check(r, s, box) != "covered" and (
                    binding not in continued
                    or check({"trace": continued[binding]}, s, box) != "covered"
                ):
                    continue
                try:
                    z = acb(x, y)
                    value = analytic(r["input"], {**params, "x": z})
                    for label, h in (
                        [("horizontal", acb(1e-6)), ("vertical", acb(0, 1e-6))]
                        if y
                        else [("horizontal", acb(1e-6))]
                    ):

                        def derivative(d):
                            return (at(z + d) - at(z - d)) / (2 * d)

                        a, b = derivative(h), derivative(h / 2)
                        tol = arb("2e-6") * abs(value) + arb("2e-9")
                        status = (
                            "unstable"
                            if not abs(a - b) < tol
                            else "agrees"
                            if abs(value - b) < tol
                            else "mismatch"
                        )
                        table.writerow(
                            [
                                case,
                                binding,
                                x,
                                y,
                                label,
                                status,
                                str(value),
                                str(b),
                                "Arb principal values on declared chart",
                            ]
                        )
                        tested += 1
                except (ValueError, TypeError, KeyError, ZeroDivisionError) as err:
                    reason = str(err)
                if tested >= 4:
                    break
            if tested >= 4:
                break
        if not tested:
            table.writerow([case, binding, "", "", "", "unavailable", "", "", reason])
