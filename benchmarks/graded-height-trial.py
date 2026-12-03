"""Measure cleared integer coefficient bounds on the degree identities for Katsura9."""

import json
import math
import sys
import time
from functools import lru_cache

from flint import fmpq


def trial(data):
    start = time.monotonic()
    cap = 12_000_000
    ops = checked = max_bits = block = 0
    modular = 0
    mod_cap = 24_000_000
    # Proth's criterion. With |coefficient| < p a zero residue implies exact zero.
    prime = (13 << 1000) + 1
    assert pow(3, prime // 2, prime) == prime - 1
    rank_prime = 1073741827
    n = len(data["input"])
    assert n == 10 and len(data["basis"]) == 272

    def charge(terms):
        nonlocal ops
        ops += terms
        if ops > cap:
            raise ValueError("projected rational work exceeds allowance")
        if time.monotonic() - start > 120:
            raise ValueError("120-second wall limit")

    # Four bits per exponent suffice for this degree-ten grevlex computation.
    def decode(polys):
        rows = []
        for f in polys:
            den = math.lcm(*(int(q[1]) for _, q in f))
            if den.bit_length() > 2048:
                raise ValueError("row denominator exceeds coefficient limit")
            row = {}
            for e, (a, b) in f:
                assert len(e) == n and sum(e) <= 10
                c = int(a) * (den // int(b))
                if c.bit_length() > 2048:
                    raise ValueError("cleared coefficient exceeds limit")
                row[sum(v << (4 * j) for j, v in enumerate(e))] = c
            rows.append(row)
        return rows

    @lru_cache(None)
    def exps(m):
        return tuple((m >> (4 * j)) & 15 for j in range(n))

    @lru_cache(None)
    def order(m):
        return (sum(exps(m)), -m)

    source = decode(data["input"])
    targets = decode(data["basis"])
    heads = [next(iter(row)) for row in targets]
    degree = [order(h)[0] for h in heads]
    widths = [sum(order(e)[0] == d for e in f) for d, f in zip(degree, targets)]
    rows = targets + source
    heights = [max(map(abs, f.values())) for f in rows]
    norms = [sum(c * c for c in f.values()) for f in rows]
    # The homogenized system has one linear and nine quadratic equations.
    # After homogenization in eleven variables, the degree-d quotient has
    # sum_{j<=d} binomial(9,j) columns, by the finite leading-form fiber.
    global_bound = []
    for d in sorted(set(degree)):
        rank = math.comb(10 + d, 10) - sum(
            math.comb(9, j) for j in range(min(9, d) + 1)
        )
        source_norm = max(norms[len(targets) :])
        target_norm = max(norms[i] for i, v in enumerate(degree) if v == d)

        # 2^k bounds the Euclidean row norm. Keep exponents as integers.
        def norm_exp(squared):
            return ((squared - 1).bit_length() + 1) // 2

        global_bound.append(
            [d, rank, rank * norm_exp(source_norm) + norm_exp(target_norm)]
        )
    result = dict(
        case="G9",
        method="projected division and bounded modular identity",
        rationalTermBudget=cap,
        modularTermBudget=mod_cap,
        bitBudget=2048,
        hadamardDegreeRankBoundExponent=global_bound,
    )
    try:
        for d in sorted(set(degree)):
            block = d
            current = [i for i in range(len(targets)) if degree[i] == d]
            prior = sorted(range(current[0]), key=widths.__getitem__)
            current_heads = {heads[i]: i for i in current}
            pivots = {}

            @lru_cache(None)
            def divisor(m):
                return next(
                    (
                        j
                        for j in prior
                        if all(x <= y for x, y in zip(exps(heads[j]), exps(m)))
                    ),
                    None,
                )

            @lru_cache(None)
            def projection(j, shift):
                return [
                    (m + shift, c)
                    for m, c in rows[j].items()
                    if m + shift in current_heads or divisor(m + shift) is not None
                ]

            for i in current:
                w = data["witness"][i]
                pending = {}
                combination = []
                coordinates = {}

                def add(j, shift, scalar):
                    combination.append((j, shift, scalar))
                    entries = projection(j, shift)
                    charge(len(entries))
                    for m, c in entries:
                        value = pending.get(m, 0) + scalar * c
                        if (
                            max(
                                value.numerator.bit_length(),
                                value.denominator.bit_length(),
                            )
                            > 2048
                        ):
                            raise ValueError("projected coefficient exceeds limit")
                        if value:
                            pending[m] = value
                        else:
                            pending.pop(m, None)

                if isinstance(w, int):
                    add(len(targets) + w, 0, fmpq(1))
                else:
                    a, b = w
                    assert a < current[0] and b < current[0]
                    lcm = sum(
                        max(x, y) << (4 * j)
                        for j, (x, y) in enumerate(zip(exps(heads[a]), exps(heads[b])))
                    )
                    add(a, lcm - heads[a], fmpq(1, targets[a][heads[a]]))
                    add(b, lcm - heads[b], fmpq(-1, targets[b][heads[b]]))
                while pending:
                    m = max(pending, key=order)
                    j = divisor(m)
                    if j is None:
                        j = current_heads[m]
                        coordinates[j] = pending[m]
                    add(j, m - heads[j], -pending[m] / targets[j][heads[j]])
                denominator = 1
                for _, _, q in combination:
                    denominator = math.lcm(denominator, int(q.denominator))
                    if denominator.bit_length() > 2048:
                        raise ValueError("identity denominator exceeds limit")
                multipliers = [
                    (j, s, int(q.numerator) * (denominator // int(q.denominator)))
                    for j, s, q in combination
                ]
                bound = sum(abs(v) * heights[j] for j, _, v in multipliers)
                max_bits = max(max_bits, bound.bit_length())
                if bound >= prime:
                    raise ValueError("coefficient bound reaches the trial modulus")
                residual = {}
                for j, shift, v in multipliers:
                    modular += len(rows[j])
                    if modular > mod_cap:
                        raise ValueError("modular identity replay exceeds allowance")
                    for m, c in rows[j].items():
                        k = m + shift
                        residual[k] = (residual.get(k, 0) + v * c) % prime
                if any(residual.values()):
                    raise ValueError("nonzero integer identity residue")
                # Independence of the leading columns is sufficient over Q.
                vec = {
                    j: (int(v.numerator) * pow(int(v.denominator), -1, rank_prime))
                    % rank_prime
                    for j, v in coordinates.items()
                }
                for k, row in pivots.items():
                    c = vec.get(k, 0)
                    if c:
                        for j, b in row.items():
                            vec[j] = (vec.get(j, 0) - c * b) % rank_prime
                k = next((j for j in current if vec.get(j)), None)
                if k is None:
                    raise ValueError("singular projected degree block")
                u = pow(vec[k], -1, rank_prime)
                pivots[k] = {j: c * u % rank_prime for j, c in vec.items() if c}
            checked += len(current)
            divisor.cache_clear()
            projection.cache_clear()
        result["stage"] = "all degree-block identities and ranks checked"
    except ValueError as exc:
        result["stop"] = str(exc)
    return dict(
        result,
        rowsChecked=checked,
        atDegree=block,
        largestBoundBits=max_bits,
        rationalTerms=ops,
        modularTerms=modular,
        elapsedMs=round((time.monotonic() - start) * 1000),
    )


if __name__ == "__main__":
    with open(sys.argv[1]) as file:
        print(json.dumps(trial(json.load(file))))
