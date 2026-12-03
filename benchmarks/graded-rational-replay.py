"""Measure exact degree-filtered membership replay for a lifted Katsura candidate."""

import json
import sys
import time
from functools import lru_cache

from flint import fmpq


def measure(candidate):
    started = time.monotonic()
    cap, bits = 12_000_000, 2048
    operations = peak = checked = degree = 0

    def charge(count):
        nonlocal operations
        operations += count
        if operations > cap:
            raise ValueError("rational verifier term-operation budget exhausted")
        if time.monotonic() - started > 120:
            raise ValueError("120-second wall limit")

    def bounded(value):
        nonlocal peak
        size = max(value.numerator.bit_length(), value.denominator.bit_length())
        peak = max(peak, size)
        if size > bits:
            raise ValueError("exact coefficient exceeds 2048 bits")
        return value

    def add_scaled(row, coeff, source):
        charge(len(source))
        for m, v in source.items():
            value = bounded(row.get(m, 0) + bounded(coeff * v))
            if value:
                row[m] = value
            else:
                row.pop(m, None)

    def decode(polys):
        return [{tuple(e): fmpq(int(a), int(b)) for e, (a, b) in f} for f in polys]

    inputs = decode(candidate["input"])
    targets = decode(candidate["basis"])
    witness = candidate["witness"]
    leads = [next(iter(row)) for row in targets]
    tails = [{k: v for k, v in f.items() if k != h} for f, h in zip(targets, leads)]
    widths = [sum(sum(e) == sum(h) for e in f) for f, h in zip(tails, leads)]
    result = dict(
        case=candidate.get("case", "G7"),
        method="exact rational degree-block membership replay",
        bitBudget=bits,
        termBudget=cap,
    )
    stable = {}
    try:
        while checked < len(targets):
            first = checked
            degree = sum(leads[first])
            end = next(
                (i for i in range(first + 1, len(leads)) if sum(leads[i]) != degree),
                len(leads),
            )
            direct = "--direct" in sys.argv
            prior = sorted(
                range(first),
                key=(lambda j: len(tails[j]))
                if direct and "--top-first" not in sys.argv
                else widths.__getitem__,
            )

            @lru_cache(maxsize=None)
            def normal(m):
                if direct:
                    return {m: fmpq(1)}
                reusable = "--no-cache" not in sys.argv and sum(m) < degree
                if reusable and m in stable:
                    return stable[m]
                for i in prior:
                    h = leads[i]
                    if any(a > b for a, b in zip(h, m)):
                        continue
                    shift = tuple(b - a for a, b in zip(h, m))
                    row = {}
                    for e, v in tails[i].items():
                        add_scaled(
                            row, -v, normal(tuple(a + b for a, b in zip(e, shift)))
                        )
                    break
                else:
                    row = {m: fmpq(1)}
                if reusable:
                    stable[m] = row
                return row

            pivots = {}
            for i in range(first, end):
                w = witness[i]
                residual = {}
                if isinstance(w, int):
                    for e, v in inputs[w].items():
                        add_scaled(residual, v, normal(e))
                else:
                    a, b = w
                    assert a < first and b < first
                    common = tuple(map(max, zip(leads[a], leads[b])))
                    assert sum(common) == degree
                    for j, sign in [(a, 1), (b, -1)]:
                        shift = tuple(c - v for c, v in zip(common, leads[j]))
                        for e, v in tails[j].items():
                            add_scaled(
                                residual,
                                sign * v,
                                normal(tuple(c + k for c, k in zip(e, shift))),
                            )
                if direct:
                    pending = residual
                    residual = {}
                    while pending:
                        m = max(
                            pending,
                            key=lambda e: (sum(e), tuple(-v for v in reversed(e))),
                        )
                        c = pending.pop(m)
                        for j in prior:
                            h = leads[j]
                            if any(a > b for a, b in zip(h, m)):
                                continue
                            shift = tuple(b - a for a, b in zip(h, m))
                            multiple = {
                                tuple(a + b for a, b in zip(e, shift)): v
                                for e, v in tails[j].items()
                            }
                            add_scaled(pending, -c, multiple)
                            break
                        else:
                            residual[m] = c
                coeff = {}
                for j in range(first, end):
                    c = residual.pop(leads[j], 0)
                    if c:
                        coeff[j] = c
                        add_scaled(residual, -c, tails[j])
                if residual:
                    raise ValueError("nonzero exact remainder")
                while coeff:
                    k = min(coeff)
                    c = coeff[k]
                    if k not in pivots:
                        charge(len(coeff))
                        pivots[k] = {j: bounded(v / c) for j, v in coeff.items()}
                        break
                    add_scaled(coeff, -c, pivots[k])
            normal.cache_clear()
            if len(pivots) != end - first:
                raise ValueError("singular degree block")
            checked = end
        result["stage"] = "all degree-block identities replayed exactly"
    except ValueError as exc:
        result["stop"] = str(exc)
    return dict(
        result,
        rowsChecked=checked,
        degree=degree,
        peakBits=peak,
        operations=operations,
        elapsedMs=round((time.monotonic() - started) * 1000),
    )


if __name__ == "__main__":
    with open(sys.argv[1]) as archive:
        print(json.dumps(measure(json.load(archive))))
