"""Taylor coefficients of mixed Lauricella parameter derivatives on an Euler segment."""

from flint import acb, acb_series, arb, ctx


def value(orders, zs, directions):
    if len(orders) != len(zs) or any(not z.real < 1 for z in zs):
        raise ValueError("unseparated Euler segment")
    return polynomial_value(
        orders, [[acb(1), -z] for z in zs], directions, acb(0), acb(1)
    )


def evaluate_polynomial(coefficients, point):
    result = coefficients[-1]
    for v in reversed(coefficients[:-1]):
        result = result * point + v
    return result


def right_half_plane(coefficients, start, end):
    """Cover the straight segment by closed dyadic panels with strict margin."""
    delta = end - start

    def cover(c, h, depth):
        interval = start + delta * acb(c + arb(0, h))
        if evaluate_polynomial(coefficients, interval).real > 0:
            return True
        if (
            depth == 10
            or not evaluate_polynomial(coefficients, start + delta * c).real > 0
        ):
            return False
        return cover(c - h / 2, h / 2, depth + 1) and cover(c + h / 2, h / 2, depth + 1)

    return cover(arb(0.5), arb(0.5), 0)


def polynomial_value(orders, polys, directions, start, end):
    if len(orders) != len(polys) or any(not p for p in polys):
        raise ValueError("invalid polynomial blocks")
    if not all(right_half_plane(p, start, end) for p in polys):
        raise ValueError("polynomial crosses the logarithm chart")
    delta = end - start

    def bases_at(t):
        point = start + delta * t
        return [evaluate_polynomial(p, point) for p in polys]

    if any(
        len(w) != len(polys)
        or not k.imag.is_zero()
        or not k.real.is_integer()
        or not 0 <= k.real <= 32
        for k, L, w in directions
    ):
        raise ValueError("logarithmic differentiation order outside evaluation budget")
    directions = [(int(k.real.unique_fmpz()), L, w) for k, L, w in directions]
    old = ctx.cap
    try:
        ctx.cap = 72

        def panel(center, half, depth):
            rad = 2 * half
            disk = acb(center) + acb(arb(0, rad), arb(0, rad))
            bases = bases_at(disk)
            if all(base.real > 0 for base in bases):
                logs = [base.log() for base in bases]

                def product(logs, one):
                    result = one
                    for q, l in zip(orders, logs, strict=True):
                        if not q.is_zero():
                            result *= (l * q).exp()
                    for k, L, weights in directions:
                        if k:
                            affine = L
                            for b, l in zip(weights, logs, strict=True):
                                if not b.is_zero():
                                    affine = affine + l * b
                            result *= affine**k
                    return result

                bound = product(logs, acb(1)).abs_upper()
                tail = 4 * half * bound * arb(2) ** (-ctx.cap)
                midpoint = product([b.log() for b in bases_at(center)], acb(1))
                if (
                    tail < arb("1e-18") * half * (1 + midpoint.abs_upper())
                    or depth >= 14
                ):
                    local = [b.log() for b in bases_at(acb_series([center, half]))]
                    series = product(local, acb_series([1]))
                    estimate = (
                        2
                        * half
                        * sum(
                            (series[k] / (k + 1) for k in range(0, ctx.cap, 2)), acb(0)
                        )
                    )
                    return estimate + acb(arb(0, tail), arb(0, tail))
            if depth >= 14:
                raise ValueError("logarithmic Euler panel budget")
            h = half / 2
            return panel(center - h, h, depth + 1) + panel(center + h, h, depth + 1)

        return panel(arb(0.5), arb(0.5), 0)
    finally:
        ctx.cap = old
