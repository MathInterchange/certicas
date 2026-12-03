"""Taylor solution of F'=U, U'=AU+V, V'=(A+B)V with a disk remainder bound."""

from flint import acb, acb_series, arb, ctx
from log_euler_parameters import evaluate_polynomial as poly


def value(n, d, b, start, end, u, v):
    old = ctx.cap
    try:
        cap = 72
        ctx.cap = cap

        def step(state, t, h, depth):
            if h.is_zero():
                return state
            radius = 2 * abs(h).abs_upper()
            disk = t + acb(arb(0, radius), arb(0, radius))
            den = poly(d, disk)
            if not den.contains(0):
                A = poly(n, disk) / den
                bound = 1 + A.abs_upper() + poly(b, disk).abs_upper()
                size = max(a.abs_upper() for a in state)
                error = size * (radius * bound).exp() * arb(2) ** (1 - cap)
                if radius * bound < 2:
                    z = acb_series([t, h])
                    a = poly(n, z) / poly(d, z)
                    # Constant polynomials still need a series container.
                    if not isinstance(a, acb_series):
                        a = acb_series([a])
                    c = a + poly(b, z)
                    F, U, V = ([s] for s in state)
                    for k in range(cap):
                        F.append(h * U[k] / (k + 1))
                        U.append(
                            h
                            * (
                                V[k]
                                + sum((a[j] * U[k - j] for j in range(k + 1)), acb(0))
                            )
                            / (k + 1)
                        )
                        V.append(
                            h
                            * sum((c[j] * V[k - j] for j in range(k + 1)), acb(0))
                            / (k + 1)
                        )
                    tail = acb(arb(0, error), arb(0, error))
                    return [sum(seq, acb(0)) + tail for seq in (F, U, V)]
            if depth == 16:
                raise ValueError(
                    "holonomic continuation exceeded its disk subdivision budget"
                )
            y = step(state, t, h / 2, depth + 1)
            return step(y, t + h / 2, h / 2, depth + 1)

        return step([acb(0), u, v], start, end - start, 0)[0]
    finally:
        ctx.cap = old
