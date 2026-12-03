"""Convergent coefficient division on a finite chain of analytic disks."""
from flint import acb, acb_series, arb, ctx
from primitive_tube import analytic, integer


def jet(expr, env, x):
    if expr == "x":
        return x
    if not isinstance(expr, list):
        return analytic(expr, env)
    op, *args = expr
    xs = [jet(v, env, x) for v in args]
    a = xs[0]
    if op == "ExpIntegralE":
        n, z = xs
        # d^k E_n(z)/dz^k = (-1)^k E_(n-k)(z).
        centre = z[0]
        if not centre.real > 0:
            raise ValueError("the E_n expansion requires Re(z)>0")
        delta = z - centre
        term = acb_series([1], prec=ctx.cap)
        result = acb_series([], prec=ctx.cap)
        for k in range(ctx.cap):
            result += centre.expint(n-k)*term
            term *= -delta/(k+1)
        return result
    if op == "Arccot":
        w = 1/a
        return w[0].atan() + (w.derivative()/(1+w*w)).integral() if isinstance(w, acb_series) else w.atan()
    if op == "Arctan":
        return a.atan()
    if op == "Coth":
        v = (2*a).exp()
        return (v+1)/(v-1)
    if op == "Sin":
        # The exponential representation preserves the working precision for
        # complex Taylor coefficients, including centres on the real axis.
        i = acb(0, 1)
        w = (i*a).exp()
        return (w-1/w)/(2*i)
    if op == "Add":
        return a+xs[1]
    if op == "Subtract":
        return a-xs[1]
    if op == "Multiply":
        return a*xs[1]
    if op == "Divide":
        return a/xs[1]
    if op == "Power":
        k = integer(xs[1]) if isinstance(xs[1], acb) else None
        return a**(k if k is not None else xs[1])
    if op == "Ln":
        return a.log()
    if op == "Exp":
        return a.exp()
    if op == "Sqrt":
        return a.sqrt()
    raise ValueError("unsupported Taylor coefficient operation "+op)


def quotient_value(args, env, *, domain_only=False):
    p, q, anchors, endpoint = args
    if anchors[0] != "List" or not 1 <= len(anchors[1:]) <= 2:
        raise ValueError("invalid anchor list")
    z = analytic(endpoint, env)
    anchors = [analytic(t, env) for t in anchors[1:]]
    remaining = 4096

    def segment(start, h, depth=0):
        nonlocal remaining
        remaining -= 1
        if remaining < 0:
            raise ValueError("Taylor disk count exceeded")
        radius = 2*h.abs_upper()
        disk_env = {**env, "x":start + acb(arb(0,radius),arb(0,radius))}
        try:
            d = analytic(q,disk_env)
            if d.contains(0):
                raise ValueError("divisor intersects zero")
            bound = (analytic(p,disk_env)/d).abs_upper()
            if not bound.is_finite():
                raise ValueError("unbounded quotient")
        except ValueError:
            if depth >= 18:
                raise ValueError("unresolved pole or branch on the anchor segment") from None
            first = segment(start,h/2,depth+1)
            return first + segment(start+h/2,h/2,depth+1)
        if domain_only:
            return acb(0)
        t = acb_series([start,h],prec=ctx.cap)
        coefficients = jet(p,env,t)/jet(q,env,t)
        if not isinstance(coefficients, acb_series):
            return h*coefficients
        # Cauchy on |t|=2 bounds the coefficient at degree j by M/2^j.
        error = h.abs_upper()*bound*arb(2)**(1-coefficients.prec)
        value = h * sum((c/(j+1) for j,c in enumerate(coefficients.coeffs())),acb(0))
        if not value.is_finite():
            raise ValueError("nonfinite Taylor coefficients")
        return value + acb(arb(0,error),arb(0,error))

    old = ctx.cap
    try:
        ctx.cap = max(48,min(96,ctx.prec))
        return sum((segment(s,z-s) for s in anchors),acb(0))/len(anchors)
    finally:
        ctx.cap = old
