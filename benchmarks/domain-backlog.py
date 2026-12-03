"""Reconcile each previously unchecked pass against the current bound audit."""

import csv
import json
import subprocess
from pathlib import Path

here = Path(__file__).parent
base = "749ad7a147ec18d380ef101a69bbeeedf2d6088f"
path = "benchmarks/results/stencil-domains.jsonl"
archived = subprocess.check_output(
    ["git", "show", f"{base}:{path}"], cwd=here, text=True
)
current = {
    r["case"]: r
    for l in (here / "results/stencil-domains.jsonl").open()
    if (r := json.loads(l))["mode"] == "kernel"
}
with (here / "results/domain-backlog.tsv").open("w") as f:
    out = csv.writer(f, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "case",
            "original binding",
            "first obstruction at 749ad7a",
            "original group",
            "current scope",
            "continuation binding",
            "remaining obstruction",
        ]
    )
    for line in archived.splitlines():
        r = json.loads(line)
        if r["mode"] != "kernel" or r["scope"] == "covered":
            continue
        now = current[r["case"]]
        group = (
            "complex stencil outside real declaration"
            if "for x in R" in r["scope"]
            else "real stencil with unresolved source guard"
        )
        out.writerow(
            [
                r["case"],
                r["binding"],
                r["scope"],
                group,
                now["scope"],
                now.get("continuationBinding", ""),
                now.get("continuationObstruction", "none"),
            ]
        )
