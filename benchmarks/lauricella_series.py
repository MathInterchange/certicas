"""Lauricella F_D(1; b; c; z) by total degree, with a Cauchy tail bound."""

from flint import acb, acb_poly, arb


def fd(orders, c, arguments, linear=0, quadratic=0):
    linear, quadratic = acb(linear), acb(quadratic)
    if len(orders) != len(arguments) or not c.imag.is_zero() or not c.real > 1:
        raise ValueError("invalid Euler parameters")
    rho = max((z.abs_upper() for z in arguments), default=arb(0))
    if any(not z.real < 1 for z in arguments):
        raise ValueError("Euler path may meet a Lauricella cut")
    if not rho < arb("0.8") or (linear.abs_upper() + quadratic.abs_upper()) > 12:
        # Change variables to remove the (possibly singular) endpoint weight:
        # (c-1)*(1-u)^(c-2) du = -dv where 1-u=v^(1/(c-1)).
        # A small endpoint panel is bounded by an interval; all other panels
        # are holomorphic for validated Arb integration.
        if any(not b.imag.is_zero() for b in orders):
            raise ValueError("non-real Lauricella order")
        power = 1 / (c - 1)

        def density(v, analytic):
            if (power - 1).is_zero():
                w = v
            elif v.imag.is_zero() and v.real >= 0:
                w = acb(v.real**power.real)
            else:
                w = v.pow(power, analytic=analytic)
            u = 1 - w
            result = (u * (linear + quadratic * u)).exp()
            for b, z in zip(orders, arguments, strict=True):
                result *= ((1 - z) + z * w).pow(-b, analytic=analytic)
            return result

        if (power - 1).is_zero():
            integral = acb.integral(density, 0, 1, rel_tol=1e-20, abs_tol=1e-20)
        else:
            eps = arb(2) ** -80
            # 0 <= v^power <= eps^power; avoid enclosing negative v due to rounding.
            w = acb(arb(0).union(eps**power.real))
            u = 1 - w
            end = (u * (linear + quadratic * u)).exp()
            for b, z in zip(orders, arguments, strict=True):
                end *= ((1 - z) + z * w).pow(-b, analytic=True)
            integral = eps * end + acb.integral(
                density, eps, 1, rel_tol=1e-20, abs_tol=1e-20, eval_limit=30000
            )
        if not integral.is_finite():
            raise ValueError("unresolved Euler integral")
        return integral
    radius = arb(2) if rho.is_zero() else min(arb(2), (1 + 1 / rho) / 2)
    # The generating function U(s)=prod(1-z*s)^(-b) solves D U'=N U.
    D, N = acb_poly([1]), acb_poly([])
    bound = arb(1)
    for b, z in zip(orders, arguments, strict=True):
        if not b.imag.is_zero():
            raise ValueError("non-real Lauricella order")
        factor = acb_poly([1, -z])
        N = N * factor + D * (b * z)
        D *= factor
        a = z.abs_upper() * radius
        bound *= (1 - a) ** (-b.real) if b.real >= 0 else (1 + a) ** (-b.real)
    N += D * acb_poly([linear, 2 * quadratic])
    bound *= (radius * (linear.abs_upper() + radius * quadratic.abs_upper())).exp()
    width = max(D.degree(), N.degree() + 1)
    coefficients = [acb(1)]
    total = acb(1)
    weight = acb(1)
    for k in range(1, 2049):
        v = (
            sum(
                (
                    (N[j - 1] - (k - j) * D[j]) * coefficients[k - j]
                    for j in range(1, min(k, width) + 1)
                ),
                acb(0),
            )
            / k
        )
        coefficients.append(v)
        weight *= k / (c + k - 1)
        total += weight * v
        # (1)_k/(c)_k <= 1, so the one-variable Cauchy estimate suffices.
        error = bound * radius ** (-k) / (radius - 1)
        if error < arb("1e-20"):
            return total + acb(arb(0, error), arb(0, error))
    raise ValueError("Lauricella tail exceeds evaluation budget")
