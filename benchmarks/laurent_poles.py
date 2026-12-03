"""Finite Laurent principal parts at all roots of a specialized denominator."""

from functools import lru_cache
from math import comb
from flint import acb, arb, fmpq, fmpq_poly, ctx


def coefficient(f, env):
    if isinstance(f, int):
        return fmpq(f)
    if isinstance(f, str):
        z = env[f]
        if not z.imag.is_zero() or not z.real.is_exact():
            raise ValueError("pole coefficients require exact real parameters")
        return z.real.fmpq()
    op, a, *args = f
    a = coefficient(a, env)
    if op == "Negate":
        return -a
    if op == "Power" and isinstance(args[0], int):
        return a ** args[0]
    b = coefficient(args[0], env)
    if op == "Add":
        return a + b
    if op == "Multiply":
        return a * b
    if op == "Subtract":
        return a - b
    if op == "Divide":
        return a / b
    raise ValueError("unsupported exact pole coefficient")


def coefficient_list(f, env):
    if f[0] == "List":
        return tuple(coefficient(v, env) for v in f[1:])
    if f[0] != "Function" or len(f) != 3 or not isinstance(f[2], str):
        raise ValueError("invalid polynomial binder")
    variable = f[2]

    def expand(v):
        if v == variable:
            return fmpq_poly([0, 1])
        if not isinstance(v, list):
            return fmpq_poly([coefficient(v, env)])
        op, a, *args = v
        p = expand(a)
        if op == "Negate":
            return -p
        if op == "Power" and isinstance(args[0], int) and 0 <= args[0] <= 64:
            if p.degree() * args[0] > 128:
                raise ValueError("degree budget")
            return p ** args[0]
        if op == "Sqrt":
            if p.degree() > 0:
                raise ValueError("nonconstant square root")
            return fmpq_poly([p[0].sqrt()])
        if op not in ("Add", "Subtract", "Multiply", "Divide") or len(args) != 1:
            raise ValueError("nonpolynomial pole coefficient")
        q = expand(args[0])
        if op == "Add":
            return p + q
        if op == "Subtract":
            return p - q
        if op == "Multiply" and p.degree() + q.degree() <= 128:
            return p * q
        if op == "Divide" and q.degree() == 0:
            return p / q[0]
        raise ValueError("nonpolynomial pole coefficient")

    return tuple(expand(f[1]).coeffs())


def shifted(p, r, k):
    return sum(
        (acb(p[i] * comb(i, k)) * r ** (i - k) for i in range(k, len(p))), acb(0)
    )


@lru_cache(maxsize=64)
def principal_parts(n, d, precision):
    N, D = fmpq_poly(list(n)), fmpq_poly(list(d))
    if not D or max(D.degree(), N.degree()) > 128:
        raise ValueError("invalid or over-budget pole expansion")
    g = N.gcd(D)
    poly, rem = divmod(N // g, D // g)
    D = D // g
    poles = []
    for r, m in D.complex_roots() if D.degree() > 0 else []:
        if r.imag.contains(0) and not r.imag.is_zero():
            raise ValueError("unresolved reality of pole")
        ds = [shifted(D, r, m + j) for j in range(m)]
        if ds[0].contains(0):
            raise ValueError("unseparated pole coefficient")
        cs = []
        for j in range(m):
            cs.append(
                (
                    shifted(rem, r, j)
                    - sum((ds[k] * cs[j - k] for k in range(1, j + 1)), acb(0))
                )
                / ds[0]
            )
        poles.append((r, cs[::-1]))
    return poly.integral(), poles


def pole_value(expr, env, analytic, clear_cut):
    _, n, d, point = expr
    q, poles = principal_parts(
        coefficient_list(n, env), coefficient_list(d, env), ctx.prec
    )
    z = analytic(point, env)
    v = acb(0)
    for c in reversed(q.coeffs()):
        v = v * z + acb(c)
    for root, cs in poles:
        delta = z - root
        if delta.contains(0):
            raise ValueError("pole in Laurent expansion")
        if root.imag.is_zero():
            u = delta**2
            clear_cut(u)
            log = u.log() / 2
        else:
            clear_cut(delta)
            log = delta.log()
        v += cs[0] * log
        for j, c in enumerate(cs[1:], 1):
            v -= c / (j * delta**j)
    if not v.is_finite():
        raise ValueError("unbounded Laurent expansion")
    return v


def serve():
    import json, sys
    from primitive_tube import analytic

    ctx.prec = 256
    formula = json.loads(sys.stdin.readline())
    for line in sys.stdin:
        try:
            p = json.loads(line)
            z = p.pop("x")
            a = analytic(formula, {**{k: acb(v) for k, v in p.items()}, "x": acb(*z)})
            if a.rad() > arb("1e-12") * (1 + a.abs_lower()):
                raise ValueError("accuracy budget")
            print(float(a.real), float(a.imag), flush=True)
        except (
            ValueError,
            TypeError,
            KeyError,
            ZeroDivisionError,
            OverflowError,
        ) as err:
            print("error", str(err), flush=True)


if __name__ == "__main__":
    serve()
