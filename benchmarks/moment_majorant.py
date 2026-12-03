"""Normal-convergence bounds for the literal factorial moment series."""

from contextvars import ContextVar
from math import factorial, lcm
from fractions import Fraction


sum_moment_terms = ContextVar("sum_moment_terms", default=False)


def majorant(term, index, env, evaluate, depends):
    from flint import acb, arb

    def require(ok):
        if not ok:
            raise ValueError("unrecognized factorial moment")

    def node(e, head, n):
        return isinstance(e, list) and len(e) == n + 1 and e[0] == head

    def constant(e, indices):
        require(not any(depends(e, v) for v in indices))
        return evaluate(e, env)

    def monomial(e, k):
        require(
            node(e, "Which", 4)
            and e[1:4] == [["Equal", k, 0], 1, "True"]
            and node(e[4], "Power", 2)
            and e[4][2] == k
        )
        return e[4][1]

    # D times a polynomial in integer summation indices is integer-valued.
    # This proves a uniform lower bound 1/D on each nonzero denominator.
    def denominator(e, indices):
        if isinstance(e, str) and e in indices:
            return 1
        if not any(depends(e, v) for v in indices):
            require(not depends(e))
            if isinstance(e, int):
                return 1
            if isinstance(e, str):
                return Fraction(str(env[e].real.fmpq())).denominator
        if node(e, "Divide", 2):
            require(isinstance(e[2], int) and e[2] != 0)
            return denominator(e[1], indices) * abs(e[2])
        if node(e, "Negate", 1):
            return denominator(e[1], indices)
        require(node(e, "Add", 2) or node(e, "Subtract", 2) or node(e, "Multiply", 2))
        a, b = [denominator(q, indices) for q in e[1:]]
        return a * b if e[0] == "Multiply" else lcm(a, b)

    def resonance(e, indices):
        require(
            node(e, "Which", 4)
            and node(e[1], "Equal", 2)
            and e[1][2] == 0
            and e[3] == "True"
            and e[4] == ["Divide", 1, e[1][1]]
        )
        delta = e[1][1]
        require(not depends(delta))
        return arb(denominator(delta, indices)).max(abs(constant(e[2], indices)))

    require(isinstance(index, str) and index != "x" and node(term, "Multiply", 2))
    coefficient, moment = term[1:]
    require(node(coefficient, "Divide", 2) and node(coefficient[2], "Factorial", 1))
    top, k = coefficient[1], coefficient[2][1]
    require(
        k == index
        or (node(k, "Add", 2) and k[1] == ["Multiply", 2, index] and k[2] in (0, 1))
    )
    sign = top[1] if node(top, "Multiply", 2) else top
    require(sign in (["Power", 1, index], ["Power", -1, index]))
    indices = [index]
    if node(top, "Multiply", 2):
        R = abs(constant(monomial(top[2], k), indices))
        if node(moment, "Which", 4):
            C = resonance(moment, indices)
        elif node(moment, "Divide", 2) and node(moment[1], "Hypergeometric1F1", 3):
            # For p=k+s>0, 1F1(1;p+1;z)/p is an Euler integral bounded by exp(|z|).
            _, one, order, z = moment[1]
            p = moment[2]
            require(
                one == 1
                and order == ["Add", p, 1]
                and node(p, "Add", 2)
                and p[1] == k
                and isinstance(p[2], int)
                and p[2] >= 1
            )
            require(node(z, "Negate", 1) and node(z[1], "Multiply", 2))
            degree, logarithm = z[1][1:]
            require(
                node(degree, "Add", 2)
                and node(degree[2], "Multiply", 2)
                and degree[2][2] == k
            )
            L = abs(constant(logarithm, indices))
            C = (abs(constant(degree[1], indices)) * L).exp()
            R *= (abs(constant(degree[2][1], indices)) * L).exp()
        else:
            # d=k+s, delta=1+m+nk >= k+1. h! / delta^h <= max(1,s)^h.
            require(node(moment, "Sum", 2))
            part, limits = moment[1:]
            require(node(limits, "Limits", 3))
            h, lo, d = limits[1:]
            require(
                isinstance(h, str)
                and h not in [*indices, "x"]
                and lo == 0
                and node(d, "Add", 2)
                and d[1] == k
                and isinstance(d[2], int)
                and d[2] >= 1
            )
            require(
                node(part, "Divide", 2)
                and node(part[1], "Multiply", 2)
                and node(part[2], "Power", 2)
            )
            delta, hplus = part[2][1:]
            require(
                hplus == ["Add", h, 1]
                and node(delta, "Add", 2)
                and node(delta[1], "Add", 2)
                and delta[1][1] == 1
                and isinstance(delta[1][2], int)
                and delta[1][2] >= 0
                and node(delta[2], "Multiply", 2)
                and delta[2][2] == k
                and isinstance(delta[2][1], int)
                and delta[2][1] >= 1
            )
            factor, power = part[1][1:]
            require(
                factor == ["Multiply", ["Power", -1, h], ["Binomial", d, h]]
                and node(power, "Multiply", 2)
                and power[1] == ["Factorial", h]
            )
            L = abs(constant(monomial(power[2], ["Subtract", d, h]), [index, h]))
            scale = L + max(1, d[2])
            C = scale ** d[2]
            R *= scale
    else:
        # Sum_l binomial(k,l) A^(k-l) B^l w(k,l); |w| <= C uniformly.
        require(node(moment, "Sum", 2))
        body, limits = moment[1:]
        require(node(limits, "Limits", 3))
        l = limits[1]
        require(
            isinstance(l, str)
            and l not in [index, "x"]
            and limits[2:] == [0, k]
            and node(body, "Multiply", 2)
        )
        pair, weight = body[1:]
        require(
            node(pair, "Multiply", 2)
            and pair[1] == ["Binomial", k, l]
            and node(pair[2], "Multiply", 2)
        )
        indices.append(l)
        A = constant(monomial(pair[2][1], ["Subtract", k, l]), indices)
        B = constant(monomial(pair[2][2], l), indices)
        R = abs(A) + abs(B)
        if node(weight, "Divide", 2) and node(weight[1], "Hypergeometric2F1", 4):
            d = ["Add", 1, ["Add", k, l]]
            gauss = weight[1]
            require(
                weight[2] == d
                and gauss[1:4] == [2, d, ["Add", 1, d]]
                and node(gauss[4], "Negate", 1)
            )
            q = constant(gauss[4][1], indices)
            # Euler integral of t^(d-1)/(1+t*q)^2, with d=k+l+1 >= 1.
            # Enclose the whole segment in 32 slabs. Failure leaves the cut open.
            distances = [
                abs(1 + arb((2 * j + 1) / 64, 1 / 64) * q).abs_lower()
                for j in range(32)
            ]
            distance = min(distances)
            if not distance > 0:
                raise ValueError("Euler path may meet a Gauss pole")
            C = 1 / distance**2
        else:
            C = resonance(weight, indices)
    bound = (C * R.exp()).abs_upper()
    require(bound.is_finite())
    if not sum_moment_terms.get():
        return acb(arb(0, bound), arb(0, bound))
    # For index >= N every occupied factorial degree is at least N,
    # including the even and odd sections. The exponential Taylor tail
    # is bounded by exp(R) R^N/N!.
    for count in (16, 32, 64, 96, 120):
        tail = bound * R**count / factorial(count)
        if tail < arb("1e-22"):
            partial = sum(
                (evaluate(term, {**env, index: acb(j)}) for j in range(count)), acb(0)
            )
            return partial + acb(arb(0, tail), arb(0, tail))
    raise ValueError("factorial series tail exceeds diagnostic budget")
