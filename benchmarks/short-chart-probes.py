"""Repeat the twelve domain diagnostics from the cohort at 247ec30."""
import json
from pathlib import Path
from flint import ctx
from derivative_diagnostic import derivative_diagnostic, diagnostic_jets

ctx.prec = 192
cases = {162, 295, 298, 307, 310, 311, 325, 328, 401, 545, 607, 609}
settings = dict(a=0.25, b=0.5, c=0.25, d=0.5, e=0.75, F=2, n=1.5, m=2, A=1, B=0.5)


seen = set()
with (Path(__file__).parent / "results/comparison.jsonl").open() as rows:
    for line in rows:
        r = json.loads(line)
        i = r["index"]
        if r["family"] != "F" or r["mode"] != "kernel" or i not in cases:
            continue
        x = 4 if i == 162 else 0.5
        if i in (607, 609):
            r = {**r, "input": diagnostic_jets(r["input"]), "value": diagnostic_jets(r["value"])}
        result = derivative_diagnostic(r, x, settings)
        print(f"F{i}\t{x}\t{result}", flush=True)
        if result == "Agrees":
            seen.add(i)
if seen != cases:
    raise SystemExit(f"Unconfirmed diagnostics: {sorted(cases - seen)}")
