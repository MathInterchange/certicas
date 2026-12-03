"""Lift a grevlex relation of rational Eco10 on quadratic splitting primes."""

import json
import math
import sys
import re
import time
from pathlib import Path
from flint import fmpz, nmod_mat, nmod_poly

HERE = Path(__file__).parent
PILOT = "G22"


def initial_terms():
    for line in (HERE / "results/comparison.jsonl").open():
        if (
            '"index":22,' not in line
            or '"family":"G"' not in line
            or '"mode":"kernel"' not in line
        ):
            continue
        row = json.loads(line)
        if (row["family"], row["index"], row["mode"]) != ("G", 22, "kernel"):
            continue
        names = row["input"]["variables"]
        leads = []
        for poly in row["value"]["basis"]:
            monomial = poly.split(" + ")[0].split(" - ")[0]
            e = [0] * len(names)
            for term in monomial.split("*"):
                v, power = re.fullmatch(r"(x\d+)(?:\^(\d+))?", term).groups()
                e[names.index(v)] = int(power or 1)
            leads.append(tuple(e))
        standard = [(0,) * len(names)]
        seen = set(standard)
        for m in standard:
            for j in range(len(names)):
                e = m[:j] + (m[j] + 1,) + m[j + 1 :]
                if e in seen:
                    continue
                seen.add(e)
                if not any(all(a <= b for a, b in zip(l, e)) for l in leads):
                    standard.append(e)
        assert len(standard) == 256
        # The elimination-coordinate pure power has a full quotient normal form.
        target = next(e for e in leads if e[-1] and not any(e[:-1]))
        return standard, (leads if "--all" in sys.argv else [target])
    raise ValueError("Missing pilot footprint")


def representatives(p, s, with_degree=False):
    d = s - 1
    # p=3 mod 4, so i^2=-1 represents the quadratic extension. Accept
    # only simple spectra splitting there; folds use one vector per orbit.
    f = nmod_poly(list(range(s, 0, -1)), p)
    x = nmod_poly([0, 1], p)
    if x.pow_mod(p * p, f) != x:
        return
    roots = []
    for g, e in f.factor()[1]:
        assert e == 1
        if g.degree() == 1:
            roots.append((-int(g[0]) % p, 0))
        else:
            assert g.degree() == 2
            c, b = map(int, g.coeffs()[:2])
            im = pow((4 * c - b * b) % p, (p + 1) // 4, p)
            h = (p + 1) // 2
            roots.extend([(-b * h % p, im * h % p), (-b * h % p, -im * h % p)])

    def mul(a, b):
        return ((a[0] * b[0] - a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)

    def inv(a):
        u = pow((a[0] ** 2 + a[1] ** 2) % p, -1, p)
        return a[0] * u % p, -a[1] * u % p

    dual = list(map(inv, roots))
    if len(set(roots + dual)) != 2 * d:
        return
    frob = [roots.index((a, -b % p)) for a, b in roots]
    seen = set()
    points = []
    for mask in range(1 << d):
        if mask in seen:
            continue
        conjugate = sum(((mask >> j) & 1) << i for j, i in enumerate(frob))
        seen.update((mask, conjugate))
        coeff = [(1, 0), (p - 1, 0)]
        for j in range(d):
            r = (dual if (mask >> j) & 1 else roots)[j]
            out = coeff + [(0, 0)]
            for k, c in enumerate(coeff):
                a, b = mul(c, r)
                u, v = out[k + 1]
                out[k + 1] = (u - a) % p, (v - b) % p
            coeff = out
        point = coeff[1:] + [mul((s, 0), inv(coeff[-1]))]
        record = (point, 1 + (mask != conjugate))
        points.append((*record, mask.bit_count()) if with_degree else record)
    return points


def sample(p, standard, target):
    points = representatives(p, 9)
    if points is None:
        return
    rows = []
    rhs = []

    def mul(a, b):
        return ((a[0] * b[0] - a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)

    for point, width in points:
        cache = {(0,) * 10: (1, 0)}

        def value(e):
            if e not in cache:
                j = next(j for j, k in enumerate(e) if k)
                cache[e] = mul(value(e[:j] + (e[j] - 1,) + e[j + 1 :]), point[j])
            return cache[e]

        vector = [value(e) for e in standard]
        values_t = [value(e) for e in target]
        for k in range(width):
            rows.append([v[k] for v in vector])
            rhs.append([v[k] for v in values_t])
    try:
        solution = nmod_mat(rows, p).solve(nmod_mat(rhs, p))
    except (ValueError, ZeroDivisionError):
        return
    return [int(v) for v in solution.entries()]


def recover(v, m):
    bound = math.isqrt((m - 1) // 2)
    a, b, c, d = m, v, 0, 1
    while b > bound:
        q = a // b
        a, b, c, d = b, a - q * b, d, c - q * d
    if not d or abs(d) > bound or math.gcd(b, d) != 1 or math.gcd(d, m) != 1:
        return None
    return (b, d) if d > 0 else (-b, -d)


def run():
    t = time.monotonic()
    standard, target = initial_terms()
    M = 1
    primes = 0
    p = 1_000_000_003
    acc = [0] * (len(standard) * len(target))
    candidate = None
    stop = "120-second case limit"
    fresh = None
    while time.monotonic() - t < 115:
        p += 4
        if not fmpz(p).is_prime():
            continue
        row = sample(p, standard, target)
        if row is None:
            continue
        if candidate and all((v * b - a) % p == 0 for v, (a, b) in zip(row, candidate)):
            stop = "target relations proposed; rational membership outstanding"
            fresh = p
            break
        if M > ((1 << 2048) - 1) // p:
            stop = "2,048-bit coefficient cap before the next CRT prime"
            break
        inv = pow(M, -1, p)
        for i, v in enumerate(row):
            acc[i] += M * (((v - acc[i] % p) * inv) % p)
        M *= p
        primes += 1
        if primes % 4 == 0:
            rec = [recover(v, M) for v in acc]
            candidate = rec if all(rec) else None
    missing = sum(recover(v, M) is None for v in acc)
    if fresh and "--write" in sys.argv:
        Path(sys.argv[sys.argv.index("--write") + 1]).write_text(
            json.dumps(
                {
                    "standard": standard,
                    "leading": target,
                    "coordinates": [[str(a), str(b)] for a, b in candidate],
                }
            )
        )
    return dict(
        case="G21",
        method="quadratic splitting primes and interpolation in the G22 standard monomials",
        target=("all target rows" if len(target) > 1 else "t^" + str(target[0][-1])),
        dimension=len(standard),
        primes=primes,
        crtBits=M.bit_length(),
        missingCoefficients=missing,
        heightLowerBoundBits=math.isqrt((M - 1) // 2).bit_length() if missing else None,
        freshPrime=fresh,
        stop=stop,
        elapsedMs=round((time.monotonic() - t) * 1000),
    )


if __name__ == "__main__":
    if "--points" in sys.argv:
        degree = int(sys.argv[sys.argv.index("--points") + 1])
        p = 1_000_000_003
        while True:
            p += 4
            if fmpz(p).is_prime() and (points := representatives(p, degree, "--components" in sys.argv)):
                print(json.dumps(dict(p=p, points=points)))
                break
    else:
        print(json.dumps(run(), separators=(",", ":")))
