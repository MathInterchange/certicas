"""Recognize exact zero parameter differences left undecided by ball arithmetic."""

from fractions import Fraction


def monomial(expr, env):
    """Return a rational multiplier and formal powers of positive constants.

    This is deliberately incomplete: unlike powers are never added. Equal
    normal forms prove equality without numerical comparison or factorization.
    """
    if isinstance(expr, int):
        return Fraction(expr), {}
    if expr == "Pi":
        return Fraction(1), {"pi": Fraction(1)}
    if isinstance(expr, str):
        v = env[expr]
        if not v.imag.is_zero() or not v.real.is_exact():
            raise ValueError("inexact parameter")
        q = v.real.fmpq()
        return Fraction(int(q.p), int(q.q)), {}
    op, child, *tail = expr
    a, powers = monomial(child, env)
    if op == "Negate":
        return -a, powers
    if op in ("Cos", "Sin"):
        if powers != {"pi": 1} or (2 * a).denominator != 1:
            raise ValueError("unresolved exact angle")
        quarter = int(2 * a) % 4
        return Fraction(((1, 0, -1, 0) if op == "Cos" else (0, 1, 0, -1))[quarter]), {}
    if len(tail) != 1:
        raise ValueError("unrecognized coefficient")
    b, others = monomial(tail[0], env)
    if op in ("Add", "Subtract"):
        if a == 0:
            return (b if op == "Add" else -b), others
        if b == 0:
            return a, powers
        if powers != others:
            raise ValueError("uncollected sum")
        c = a + b if op == "Add" else a - b
        return c, powers if c else {}
    if op == "Power":
        if (
            others
            or abs(b) > 128
            or (not a and b <= 0)
            or (a < 0 and b.denominator != 1)
        ):
            raise ValueError("unresolved constant power")
        if not a:
            return Fraction(0), {}
        factors = {v: k * b for v, k in powers.items()}
        if b.denominator == 1:
            c = a ** int(b)
        else:
            c = Fraction(1)
            if a != 1:
                factors[a] = factors.get(a, 0) + b
    elif op in ("Multiply", "Divide"):
        c = a * b if op == "Multiply" else a / b
        factors = dict(powers)
        for v, k in others.items():
            factors[v] = factors.get(v, 0) + (k if op == "Multiply" else -k)
    else:
        raise ValueError("unrecognized coefficient")
    for v, k in list(factors.items()):
        if isinstance(v, Fraction) and k.denominator == 1:
            if abs(k) > 128:
                raise ValueError("constant power budget")
            c *= v ** int(k)
            del factors[v]
    return c, {v: k for v, k in factors.items() if k and c}


def equal_parameters(left, right, env):
    try:
        # x can never serve as an exact scalar for a varying stencil.
        fixed = {name: v for name, v in env.items() if name != "x"}
        return monomial(left, fixed) == monomial(right, fixed)
    except (ValueError, KeyError, TypeError, ZeroDivisionError, OverflowError):
        return False
