"""Probe archived primitives near zeros, cancellation and principal branch boundaries."""

import csv
import json
from pathlib import Path
from runpy import run_path
from flint import acb, arb, ctx
from derivative_diagnostic import derivative_diagnostic

here = Path(__file__).resolve().parent
check = run_path(str(here / "stencil-domains.py"))["check"]
ctx.prec = 200
# F289 has a fourth-order zero at zero. F253 subtracts cos(x) from one.
# F362 crosses the removable secant double zero at -e/f. H354 has
# a principal atanh branch endpoint at (1/c)^(1/n).
probes = {
    "F289": ([0.015625, -0.015625], 22),
    "F253": ([0.00390625, -0.00390625], 25),
    "F362": ([0.5], 18),
    "F593": ([], 24),
    "H354": ([], 24),
}
with (here / "results/integration-stencils.tsv").open() as f:
    stencils = {r["case"]: r for r in csv.DictReader(f, delimiter="\t")}
seen = set()
for line in (here / "results/comparison.jsonl").open():
    r = json.loads(line)
    k = r["family"] + str(r["index"])
    if r["mode"] != "kernel" or k not in probes:
        continue
    s = stencils[k]
    p = dict(pair.split("=") for pair in s["parameters"].split(","))
    points, bits = probes[k]
    if k == "F362":
        z = -float(p["e"]) / float(p["f"])
        points = points + [z - 0.0078125, z + 0.0078125]
    if k == "F593":
        # The two real lips coalesce at the excluded acoth singularity.
        endpoint = 1 / float(p["a"])
        points = [endpoint - 2**-10, endpoint + 2**-10]
    if k == "H354":
        endpoint = float(p["c"]) ** (-1 / float(p["n"]))
        points = [endpoint - 0.0009765625, endpoint - 0.00390625]
    for x in points:
        box = acb(arb(x, arb(2) ** (1 - bits)))
        scope = check(r, s, [("stress", box)])
        if scope != "covered":
            raise ValueError(f"{k} at {x} outside the receipt: {scope}")
        status = derivative_diagnostic(r, x, p, step_bits=bits, relative_only=True)
        if status != "Agrees":
            raise ValueError(f"{k} at {x}: {status}")
        print(f"{k}  {x:.12g}  relative derivative agrees")
    seen.add(k)
if seen != set(probes):
    raise ValueError("Missing precision-audit case")
