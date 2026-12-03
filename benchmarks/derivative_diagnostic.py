"""Supplemental numerical differentiation of archived literal candidates."""

from flint import acb, arb, ctx
from primitive_tube import analytic
from moment_majorant import sum_moment_terms
from wave_transport import compile_expr, TaylorTransport


class EnclosedTransport(TaylorTransport):
    """Keep the Taylor enclosure through subtraction at nearby abscissae."""

    @staticmethod
    def rounded(result):
        return result


def derivative_diagnostic(
    r, x, parameters, *, step_bits=18, relative_only=False, keep_enclosure=False
):
    """Compare two central differences on the suggested component; never used in grading."""
    p = {k: float(v) for k, v in parameters.items()}
    env = {k: acb(v) for k, v in p.items()}
    args = r["value"]

    def direct(f, z):
        try:
            return analytic(f, {**env, "x": z})
        except (ValueError, TypeError, KeyError, AttributeError, IndexError):
            return compile_expr(f, p)(z)

    sum_token = sum_moment_terms.set(True)
    previous_cap = ctx.cap
    try:
        ctx.cap = 88
        transport = EnclosedTransport if keep_enclosure else TaylorTransport
        if isinstance(args, list) and args[0] == "TaylorTransport":
            candidate = transport(args, p)
        elif (
            isinstance(args, list)
            and args[0] == "Apply"
            and args[1][0] == "Function"
            and args[1][1][0] == "TaylorTransport"
            and args[1][2] == "x"
        ):
            inner = transport(args[1][1], p)
            coordinate = compile_expr(args[2], p)
            candidate = lambda z: inner(coordinate(z))
        else:
            candidate = lambda z: direct(args, z)
        z = acb(x)
        expected = direct(r["input"], z)

        def diff(h):
            return (acb(candidate(z + h)) - acb(candidate(z - h))) / (2 * h)

        h = arb(2) ** (-step_bits)
        a, b = diff(h), diff(h / 2)
        if not all(q.is_finite() for q in (a, b, expected)):
            return "Nonfinite evaluation"
        tolerance = arb("0.000001") * (
            abs(expected) if relative_only else 1 + abs(expected)
        )
        if abs(a - b) < tolerance:
            if abs(b - expected) < tolerance:
                return "Agrees"
            if abs(b - expected) > tolerance:
                return "Mismatch"
        return "Inconclusive"
    except (
        ValueError,
        AttributeError,
        IndexError,
        TypeError,
        KeyError,
        ZeroDivisionError,
        OverflowError,
    ):
        return "Evaluator unavailable"
    finally:
        ctx.cap = previous_cap
        sum_moment_terms.reset(sum_token)


def diagnostic_jets(f):
    """At m=2 use the entire functions f=exp and g=1+x."""
    if not isinstance(f, list):
        return f
    if f == ["f", "x"] or f[0] == "FormalDerivativeAt" and f[2] == ["f", "x"]:
        return ["Exp", "x"]
    if f == ["g", "x"]:
        return ["Add", 1, "x"]
    if f == ["FormalDerivativeAt", 1, ["g", "x"]]:
        return 1
    return [f[0], *(diagnostic_jets(t) for t in f[1:])]
