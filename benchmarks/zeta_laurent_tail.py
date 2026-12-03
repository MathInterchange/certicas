"""Ball enclosure of the explicit positive-index Hurwitz Laurent tail."""
from flint import acb, arb, ctx


def series(term, index, env, evaluate):
    try:
        # Bind every operation, exponent and occurrence of the summation index.
        a = term[1][2][2]
        z = term[2][1][1]
    except (TypeError, IndexError):
        raise ValueError("unrecognized Hurwitz moment series") from None
    expected = ["Multiply", ["Multiply", ["Divide", ["Add", index, 3], index],
                ["HurwitzZeta", ["Add", index, 4], a]], ["Power", ["Negate", z], index]]
    def mentions(f, name):
        return f == name or isinstance(f, list) and any(mentions(t, name) for t in f[1:])
    if (term != expected or not isinstance(index, str) or index in env or index == "x"
            or mentions(a, index) or mentions(z, index)):
        raise ValueError("unrecognized Hurwitz moment series")
    a, z = evaluate(a, env), evaluate(z, env)
    if not a.imag.is_zero() or not a.real > 0:
        raise ValueError("positive real Hurwitz shift required")
    rho = z.abs_upper() / a.real
    if not rho < 1:
        raise ValueError("outside the Hurwitz Laurent disk")
    M = 4 * acb(4).zeta(a).abs_upper() / (1 - rho)
    target = arb(2) ** -min(ctx.prec - 8, 160)
    S, power, bound = acb(0), acb(1), M * rho
    for j in range(1, 513):
        power *= -z
        S += power * acb(j + 4).zeta(a) * (j + 3) / j
        bound *= rho
        if bound < target:
            return S + acb(arb(0, bound), arb(0, bound))
    raise ValueError("Hurwitz tail exceeds the interval evaluation budget")


def continued(a, b, x):
    """Sum the explicit real primitives of the poles A=k+a, including A=0."""
    if any(not v.imag.is_zero() for v in (a,b,x)) or x.contains(0) or b.contains(0):
        raise ValueError("the real Hurwitz chart requires x and b nonzero")
    z = b*x
    logx = abs(x.real).log()
    result = acb(0)
    for k in range(4097):
        A = a+k
        if A.real > 2*z.abs_upper() and A.real > 0:
            break
        if (A+z).contains(0):
            raise ValueError("Hurwitz argument meets a nonpositive integer")
        if A.is_zero():
            result -= 1/(4*b*b*x**4)
            continue
        if A.contains(0):
            raise ValueError("cannot separate a coalescing pole")
        W = 1+z/A
        if W.contains(0):
            raise ValueError("could not separate the shifted logarithmic pole")
        result += (-1/(2*A**2*x**2)+2*b/(A**3*x)
                   +b**2/A**4*(3*(logx-abs(W.real).log())+1/W-1))
    else:
        raise ValueError("Hurwitz shift count exceeds interval budget")
    result += -acb(2).zeta(A)/(2*x*x)+2*b*acb(3).zeta(A)/x+3*b*b*acb(4).zeta(A)*logx
    rho = z.abs_upper()/A.real
    bound = 4*b.abs_upper()**2*acb(4).zeta(A).abs_upper()/(1-rho)
    target = arb(2)**-min(ctx.prec-8,160)
    power = acb(1)
    for j in range(1,513):
        power *= -z
        result += b*b*power*acb(j+4).zeta(A)*(j+3)/j
        bound *= rho
        tail = bound*rho
        if tail < target:
            return result + acb(arb(0,tail),arb(0,tail))
    raise ValueError("Hurwitz continuation tail exceeds interval budget")
