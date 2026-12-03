"""Principal 2F1(1,s;1+s;z) near one, by DLMF 15.8.10 at m=0."""
from flint import acb, arb, ctx


def value(s, z):
    w = 1 - z
    radius = w.abs_upper()
    if not radius < 1 or w.contains(0) or (w.imag.contains(0) and not w.real > 0):
        raise ValueError("outside the logarithmic Gauss chart")
    # A_n times D_n is the nth term. Digamma's difference equation
    # updates D without subtracting two nearly equal digamma values.
    A, D, total = s, acb(1).digamma() - s.digamma() - w.log(), acb(0)
    size = s.abs_upper()
    for n in range(512):
        if n > size:
            ratio = radius * max(arb(1), (n + size)/(n + 1))
            if ratio < 1:
                gap = 1 - ratio
                drift = 1/arb(n+1) + 1/(n-size)
                tail = A.abs_upper() * (D.abs_upper()/gap + drift*ratio/gap**2)
                if tail < arb(2)**-min(ctx.prec-8,160):
                    return total + acb(arb(0,tail),arb(0,tail))
        total += A * D
        D += 1/arb(n+1) - 1/(n+s)
        A *= w*(n+s)/(n+1)
    raise ValueError("logarithmic Gauss expansion exceeds budget")
