"""Normally convergent binomial expansion with an explicit tail enclosure."""

from flint import acb, arb


def moment(intercept, k, m, d, e, r, q, p, y):
    for scalar in (intercept, k, m, d, e, r, q, p):
        if not scalar.is_finite() or not scalar.imag.is_zero():
            raise ValueError("non-real moment parameter")
    if not (y.real > 0 and d.real > 0) or k.contains(0):
        raise ValueError("invalid log coordinate, order or scale")
    log_y = y.log()
    t = intercept + k * log_y
    finite = q.real.is_integer() and q.real >= 0
    if finite and p.real.is_integer() and p.real < 0:
        if t.real.contains(0):
            raise ValueError("singular log-moment component")
        n = int(q.real.unique_fmpz())
        order = -int(p.real.unique_fmpz())
        if max(n, order) > 1024:
            raise ValueError("finite log moment exceeds evaluation budget")
        from math import comb

        total = acb(0)
        for j in range(n + 1):
            rate = (m + 1 + r * j) / k
            u = rate * t
            # log(t²)/2 is real on both real components; the remaining
            # exponential-integral series is entire, including at rate=0.
            primitive = (t * t).log() / 2 + u * u.hypgeom([1, 1], [2, 2])
            for h in range(1, order):
                primitive = (rate * primitive - u.exp() / t**h) / h
            total += (
                comb(n, j) * d ** (n - j) * e**j * (-rate * intercept).exp() * primitive
            )
        return total / k
    if not p.real > -1:
        raise ValueError("unsupported logarithmic order")
    if not (p.real.is_integer() or (t.real > 0 and intercept.real > 0)):
        raise ValueError("logarithmic power cut")
    ratio = e / d
    target_ratio = ratio * (r * log_y).exp()
    rho = max(ratio.abs_upper(), target_ratio.abs_upper())
    if not finite and not rho < 1:
        raise ValueError("outside binomial convergence disk")

    def power(v, n):
        return v ** int(n.real.unique_fmpz()) if n.real.is_integer() else v**n

    anchor_weight = power(intercept, p + 1)
    target_weight = power(t, p + 1) * ((m + 1) * log_y).exp()
    scale = d**q / (k * (p + 1))
    # Bound the difference of the two Kummer moments by their integral
    # along the straight segment from intercept to t. This also works when
    # the binomial series would diverge at the zero of the log weight.
    height = (
        max(t.abs_upper(), intercept.abs_upper())
        if p.real >= 0
        else min(t.real.lower(), intercept.real.lower())
    )
    envelope = (
        (d**q * log_y).abs_upper()
        * power(acb(height), p).abs_upper()
        * arb(1).max(((m + 1) * log_y).real.exp())
    )
    total, coefficient = acb(0), acb(1)
    anchor_factor, target_factor = acb(1), acb(1)
    for j in range(1024):
        rate = (m + 1 + r * j) / k
        # Kummer's transformation keeps the large exponential in the ratio.
        if p.real.is_integer() and 0 <= p.real <= 32 and not rate.contains(0):

            def polynomial(v):
                result = acb(1)
                for power in range(1, int(p.real.unique_fmpz()) + 1):
                    result = v**power - power * result / rate
                return result * (p + 1) / rate

            target = target_factor * ((m + 1) * log_y).exp() * polynomial(t)
            anchor = anchor_factor * polynomial(intercept)
        else:
            target = target_weight * target_factor * (-rate * t).hypgeom_1f1(1, p + 2)
            anchor = (
                anchor_weight
                * anchor_factor
                * (-rate * intercept).hypgeom_1f1(1, p + 2)
            )
        total += coefficient * (target - anchor)
        coefficient *= (q - j) / (j + 1)
        if coefficient.is_zero():
            return scale * total
        target_factor *= target_ratio
        anchor_factor *= ratio
        bound = rho * (1 + (q + 1).abs_upper() / (j + 2))
        if bound < 1:
            tail = envelope * coefficient.abs_upper() * rho ** (j + 1) / (1 - bound)
            if tail < arb("1e-20"):
                return scale * total + acb(arb(0, tail), arb(0, tail))
    raise ValueError("binomial moment tail exceeds the evaluation budget")
