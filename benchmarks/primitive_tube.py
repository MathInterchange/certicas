"""Interval proof that the submitted principal expressions are holomorphic on a tube."""

from math import comb, factorial
from moment_majorant import majorant
from flint import acb, arb, fmpq, fmpq_poly
from functools import lru_cache


class Obstruction(ValueError):
    """An unsupported operation or a known restriction that subdivision cannot fix."""


def depends(e, name="x"):
    return any(depends(a, name) for a in e[1:]) if isinstance(e, list) else e == name


def integer(a):
    if a.imag.is_zero() and a.real.is_integer():
        return int(a.real.unique_fmpz())


def clear_cut(z):
    if z.imag.contains(0) and not z.real > 0:
        raise ValueError("principal logarithm or power meets its cut")


def selector_value(e, env):
    # A branch selector only needs a rigorously constant truth value on an
    # open neighbourhood. A modulus can have such a bound without being
    # holomorphic as a factor in the returned expression.
    if isinstance(e, list) and e[0] in ("Abs", "Re", "Im"):
        a = selector_value(e[1], env)
        return acb(abs(a) if e[0] == "Abs" else a.real if e[0] == "Re" else a.imag)
    if isinstance(e, list) and e[0] in ("Add", "Subtract", "Multiply", "Divide"):
        op, left, right = e
        a, b = selector_value(left, env), selector_value(right, env)
        if op == "Add":
            return a + b
        if op == "Subtract":
            return a - b
        if op == "Multiply":
            return a * b
        if b.contains(0):
            raise ValueError("unseparated divisor in branch selector")
        return a / b
    return analytic(e, env)


def predicate(e, env):
    if e == "True":
        return True
    op, *args = e
    if op in ("And", "Or"):
        choices = [predicate(v, env) for v in args]
        return all(choices) if op == "And" else any(choices)
    a = selector_value(args[0], env)
    if op == "Element" and args[1] == "Integers" and a.imag.is_zero():
        if integer(a) is not None:
            return True
        if not a.real.contains_integer():
            return False
    else:
        b = selector_value(args[1], env)
        if op in ("Equal", "NotEqual"):
            if (a - b).is_zero():
                return op == "Equal"
            if not (a - b).contains(0):
                return op == "NotEqual"
        if a.imag.is_zero() and b.imag.is_zero():
            if op in ("Greater", "GreaterEqual"):
                if a.real > b.real or (
                    not depends(e) and op == "GreaterEqual" and a.real >= b.real
                ):
                    return True
                if a.real < b.real or (
                    not depends(e) and op == "Greater" and a.real <= b.real
                ):
                    return False
            if op == "Less":
                if a.real < b.real:
                    return True
                if a.real > b.real or (not depends(e) and a.real >= b.real):
                    return False
    if op in (
        "Equal",
        "NotEqual",
        "Greater",
        "GreaterEqual",
        "Less",
        "LessEqual",
    ) and not depends(e):
        from parameter_monomial import equal_parameters

        if equal_parameters(args[0], args[1], env):
            return op in ("Equal", "GreaterEqual", "LessEqual")
    if depends(e):
        raise ValueError("unseparated branch boundary")
    raise Obstruction("undecided parameter branch")


@lru_cache(maxsize=128)
def roots_of(coefficients, precision):
    # Precision belongs in the cache key when a caller changes its Arb context.
    polynomial = fmpq_poly([fmpq(n, d) for n, d in coefficients])
    roots = polynomial.complex_roots()
    if (
        polynomial.degree() < 1
        or len(roots) != polynomial.degree()
        or any(m != 1 for _, m in roots)
    ):
        raise Obstruction("unseparated or repeated logarithmic root")
    return [r for r, _ in roots]


def literal_rational(e):
    if isinstance(e, int):
        return (e, 1)
    if (
        isinstance(e, list)
        and len(e) == 3
        and e[0] == "Divide"
        and all(isinstance(t, int) for t in e[1:])
        and e[2] != 0
    ):
        return (e[1], e[2])
    raise Obstruction("root polynomial requires rational coefficients")


RECIPROCAL_INVERSE = {
    "Arccot": "Arctan",
    "Arcsec": "Arccos",
    "Arccsc": "Arcsin",
    "Arccoth": "Arctanh",
    "Arcsech": "Arccosh",
    "Arccsch": "Arcsinh",
}


def analytic(e, env):
    if isinstance(e, int):
        return acb(e)
    if isinstance(e, str):
        if e == "Pi":
            return acb(arb.pi())
        if e == "ImaginaryUnit":
            return acb(0, 1)
        return env[e]
    op, *args = e
    if op == "HurwitzPolePrimitive" and len(args) == 3:
        from zeta_laurent_tail import continued
        return continued(*(analytic(v,env) for v in args))
    if op == "QuotientTaylorSeries":
        from quotient_series import quotient_value
        return quotient_value(args, env)
    if op in RECIPROCAL_INVERSE:
        return analytic([RECIPROCAL_INVERSE[op], ["Divide", 1, args[0]]], env)
    if (
        op == "ConfluentEulerMoment"
        and len(args) == 4
        and args[0][0] == args[1][0] == "List"
    ):
        from lauricella_series import fd

        return fd(
            [analytic(v, env) for v in args[0][1:]],
            acb(2),
            [analytic(v, env) for v in args[1][1:]],
            analytic(args[2], env),
            analytic(args[3], env),
        )
    if (
        op == "LauricellaFD"
        and len(args) == 4
        and args[0] == 1
        and args[1][0] == args[3][0] == "List"
    ):
        from lauricella_series import fd

        return fd(
            [analytic(v, env) for v in args[1][1:]],
            analytic(args[2], env),
            [analytic(v, env) for v in args[3][1:]],
        )
    if op in ("LauricellaParameterDerivative", "PolynomialLauricellaMoment"):
        from log_euler_parameters import value, polynomial_value

        def values(v):
            if v[0] != "List":
                raise ValueError("invalid parameter vector")
            return [analytic(t, env) for t in v[1:]]

        if op == "PolynomialLauricellaMoment":
            blocks, q, moments, start, end = args
            if blocks[0] != "List":
                raise ValueError("invalid polynomial block list")
        else:
            q, z, moments = args
        if moments[0] != "List":
            raise ValueError("invalid parameter directions")
        directions = [
            (analytic(k, env), analytic(L, env), values(w))
            for _, k, L, w in moments[1:]
        ]
        if op == "PolynomialLauricellaMoment":
            return polynomial_value(
                values(q),
                [values(b) for b in blocks[1:]],
                directions,
                analytic(start, env),
                analytic(end, env),
            )
        return value(values(q), values(z), directions)
    if op == "Floor":
        v = selector_value(args[0], env)
        if not v.imag.is_zero() or not v.real.floor().is_exact():
            raise ValueError("unseparated floor boundary")
        return acb(v.real.floor())
    if op=="TriangularHolonomicPrimitive":
        from triangular_holonomic import value
        n,d,b,start,end,u,v=args
        if any(c[0]!="List" or len(c)<2 for c in (n,d,b)):
            raise ValueError("invalid holonomic polynomial coefficients")
        return value(*([analytic(z,env) for z in c[1:]] for c in (n,d,b)),*(analytic(z,env) for z in (start,end,u,v)))
    if op == "HarmonicPolylog" and args[0][0]=="List":
        from harmonic_polylog import value
        return value(args[0][1:],analytic(args[1],env))
    if op == "LerchPhi":
        z, s, a = (analytic(v, env) for v in args)
        if not (a.real > 0 and z.real < 1):
            raise ValueError("outside Lerch chart")
        return z.lerch_phi(s, a)
    if op == "LogarithmicIntegral":
        z = analytic(args[0], env)
        clear_cut(z)
        w = z.log()
        square = w**2
        clear_cut(square)
        return arb.const_euler() + square.log()/2 + w*w.hypgeom([1, 1], [2, 2])
    if op == "Ein":
        z = analytic(args[0], env)
        return z * (-z).hypgeom([1, 1], [2, 2])
    if op in ("ExpIntegralE", "HurwitzZeta"):
        s, z = (analytic(v, env) for v in args)
        if not z.real > 0:
            raise ValueError("outside principal special-function chart")
        return z.expint(s) if op == "ExpIntegralE" else s.zeta(z)
    if op in ("LambertW", "Digamma", "LogGamma"):
        z = analytic(args[0], env)
        if not z.real > 0:
            raise ValueError("outside principal special-function chart")
        return getattr(
            z, {"LambertW": "lambertw", "Digamma": "digamma", "LogGamma": "lgamma"}[op]
        )()
    if op in ("Gamma", "LowerGamma") and len(args) == 2:
        shape, z = (analytic(v, env) for v in args)
        clear_cut(z)
        return z.gamma_upper(shape) if op == "Gamma" else z.gamma_lower(shape)
    if op == "BinomialKummerMoment":
        from binomial_kummer import moment

        return moment(*(analytic(v, env) for v in args))
    if op == "LaurentPoleSum":
        from laurent_poles import pole_value

        return pole_value(e, env, analytic, clear_cut)
    if op == "Which":
        for cond, body in zip(args[::2], args[1::2], strict=True):
            if predicate(cond, env):
                return analytic(body, env)
        raise Obstruction("missing branch")
    if op == "Sum":
        _, idx, lo, hi = args[1]
        if hi == "PositiveInfinity":
            if lo == 1:
                from zeta_laurent_tail import series
                return series(args[0], idx, env, analytic)
            if lo != 0:
                raise Obstruction("unsupported series lower limit")
            try:
                return majorant(args[0], idx, env, analytic, depends)
            except ValueError as exc:
                if str(exc) == "unrecognized factorial moment":
                    raise Obstruction(
                        "series needs a normal-convergence proof"
                    ) from exc
                raise
        if idx == "x" or depends(lo) or depends(hi):
            raise Obstruction("variable summation limits")
        a, b = [integer(analytic(v, env)) for v in (lo, hi)]
        if a is None or b is None or b - a > 256:
            raise Obstruction("finite sum budget or order")
        return sum(
            (analytic(args[0], {**env, idx: acb(j)}) for j in range(a, b + 1)), acb(0)
        )
    if op in ("Abs", "Re", "Im") and depends(args[0]):
        raise Obstruction("nonholomorphic " + op)
    if op == "HypergeometricPFQ":
        A, B, Z = args
        if A[0] != "List" or B[0] != "List" or max(len(A), len(B)) > 9 or len(A) > len(B) + 1:
            raise Obstruction("outside convergent pFq parameter chart")
        a, b = ([analytic(t, env) for t in items[1:]] for items in (A, B))
        z = analytic(Z, env)
        if any(not t.real > 0 for t in b) or (len(a) == len(b) + 1 and not abs(z) < 1):
            raise ValueError("pFq parameter pole or argument outside series disk")
        return z.hypgeom(a, b)
    if op in ("EllipticF", "EllipticE"):
        phi, m = (analytic(t, env) for t in args)
        if not (abs(m) * abs(phi.imag).cosh() ** 2 < 1 or
                abs(m) * (abs(phi) * abs(phi.imag).cosh()) ** 2 < 1):
            raise ValueError("Legendre integration path can meet the square-root cut")
        return (acb.elliptic_f if op == "EllipticF" else acb.elliptic_e_inc)(phi, m)
    if op == "Polygamma":
        order, z = (analytic(t, env) for t in args)
        n = integer(order)
        if n is None or n < 0 or n > 256 or not z.real > 0:
            raise ValueError("positive real part and bounded nonnegative integer order required")
        return z.polygamma(n)
    if op == "RootSum":
        from flint import ctx
        polynomial, function = args
        if polynomial[0] != "List" or function[0] != "Function" or len(function) != 3:
            raise Obstruction("invalid algebraic root sum")
        _, body, name = function
        if not isinstance(name, str) or name in ("x", "Pi", "ImaginaryUnit"):
            raise Obstruction("invalid root binder")
        roots = roots_of(tuple(literal_rational(c) for c in polynomial[1:]), ctx.prec)
        return sum((analytic(body, {**env, name: r}) for r in roots), acb(0))
    if op in ("ComplexLogSum", "RealPoleLogSum"):
        from flint import ctx

        polynomial, weights, point = args
        if (
            polynomial[0] != "List"
            or weights[0] != "List"
            or any(depends(w) for w in weights[1:])
        ):
            raise Obstruction("variable root polynomial or residues")
        roots = roots_of(tuple(literal_rational(c) for c in polynomial[1:]), ctx.prec)
        z = analytic(point, env)
        result = acb(0)
        for root in roots:
            displacement = z - root
            if op == "RealPoleLogSum" and root.imag.contains(0):
                if not root.imag.is_zero():
                    raise ValueError("unresolved reality of an isolated pole")
                square = displacement**2
                clear_cut(square)
                logarithm = square.log() / 2
            else:
                clear_cut(displacement)
                logarithm = displacement.log()
            residue = acb(0)
            for w in reversed(weights[1:]):
                residue = residue * root + analytic(w, env)
            result += residue * logarithm
        if not result.is_finite():
            raise ValueError("unbounded logarithmic root sum")
        return result
    if op in ("AlgebraicLogSum", "AppellF1", "List"):
        raise Obstruction("no analytic enclosure for " + op)
    xs = [analytic(v, env) for v in args]
    a = xs[0]
    if op == "Add":
        v = sum(xs, acb(0))
    elif op == "Subtract":
        v = a - xs[1]
    elif op == "Multiply":
        v = acb(1)
        for t in xs:
            v *= t
    elif op == "Negate":
        v = -a
    elif op == "Divide":
        if xs[1].contains(0):
            raise ValueError("denominator may vanish")
        v = a / xs[1]
    elif op == "Power":
        k = integer(xs[1]) if not depends(args[1]) else None
        if k is None:
            clear_cut(a)
            v = a.pow(xs[1], analytic=True)
        elif k < 0 and a.contains(0):
            raise ValueError("negative power meets zero")
        else:
            v = a**k
    elif op in ("Sqrt", "Ln", "ExpIntegralEi", "CosIntegral", "CoshIntegral"):
        clear_cut(a)
        v = getattr(
            a,
            {
                "Sqrt": "sqrt",
                "Ln": "log",
                "ExpIntegralEi": "ei",
                "CosIntegral": "ci",
                "CoshIntegral": "chi",
            }[op],
        )()
    elif op == "Arccosh":
        if a.imag.contains(0) and not a.real > 1:
            raise ValueError("inverse hyperbolic cosine cut")
        v = a.acosh()
    elif op in ("Arcsin", "Arccos", "Arctanh"):
        if a.imag.contains(0) and not (-1 < a.real and a.real < 1):
            raise ValueError("inverse-function cut")
        v = getattr(a, {"Arcsin": "asin", "Arccos": "acos", "Arctanh": "atanh"}[op])()
    elif op in ("Arctan", "Arcsinh"):
        if a.real.contains(0) and not (-1 < a.imag and a.imag < 1):
            raise ValueError("inverse-function cut")
        v = getattr(a, {"Arctan": "atan", "Arcsinh": "asinh"}[op])()
    elif op in ("Sec", "Csc", "Cot", "Sech", "Csch", "Coth"):
        n, d = {
            "Sec": (1, a.cos),
            "Csc": (1, a.sin),
            "Cot": (a.cos, a.sin),
            "Sech": (1, a.cosh),
            "Csch": (1, a.sinh),
            "Coth": (a.cosh, a.sinh),
        }[op]
        den = d()
        if den.contains(0):
            raise ValueError("wave pole")
        v = (1 if n == 1 else n()) / den
    elif op == "PolyLog" and not depends(args[0]):
        order = integer(a)
        if order is None or not 2 <= order <= 258:
            raise ValueError("polylogarithm order outside evaluator budget")
        z = xs[1]
        if z.imag.contains(0) and not z.real < 1:
            raise ValueError("polylogarithm cut")
        v = z.polylog(order)
    elif op in ("Hypergeometric1F1", "Hypergeometric2F1"):
        if (
            any(depends(t) for t in args[:-1])
            or not xs[-2].real > 0
            and (not xs[-2].imag.is_zero() or xs[-2].real.contains_integer())
        ):
            raise Obstruction("hypergeometric parameter pole unresolved")
        z = xs[-1]
        if op == "Hypergeometric2F1" and not depends(args[-1]) and (z - 1).is_zero():
            a, b, c = xs[:-1]
            excess = c - a - b
            if not excess.real > 0:
                raise ValueError(
                    "unproved convergence of constant Gauss value at unity"
                )
            # Gauss summation (DLMF 15.4.20). The fixed value is constant
            # in x even though z=1 can be a branch point as a function of z.
            v = c.gamma() * excess.gamma() * (c - a).rgamma() * (c - b).rgamma()
        else:
            if op == "Hypergeometric2F1" and z.imag.contains(0) and not z.real < 1:
                raise ValueError("Gauss cut")
            v = (z.hypgeom_1f1 if op == "Hypergeometric1F1" else z.hypgeom_2f1)(
                *xs[:-1]
            )
            if (not v.is_finite() and op == "Hypergeometric2F1"
                    and args[0] == 1 and args[2] == ["Add", 1, args[1]]
                    and not xs[1].imag.contains(0)):
                from zero_balanced_gauss import value
                v = value(xs[1], z)
    elif op in ("Factorial", "Binomial"):
        ks = [integer(v) for v in xs]
        if any(depends(t) for t in args) or any(
            k is None or k < 0 or k > 256 for k in ks
        ):
            raise Obstruction("nonconstant combinatorial coefficient")
        v = acb((factorial if op == "Factorial" else comb)(*ks))
    elif op in ("Abs", "Re", "Im"):
        v = acb(abs(a) if op == "Abs" else a.real if op == "Re" else a.imag)
    else:
        fn = {
            "Exp": "exp",
            "Sin": "sin",
            "Cos": "cos",
            "Tan": "tan",
            "Sinh": "sinh",
            "Cosh": "cosh",
            "Tanh": "tanh",
            "Erf": "erf",
            "Erfc": "erfc",
            "Erfi": "erfi",
            "FresnelS": "fresnel_s",
            "FresnelC": "fresnel_c",
            "SinIntegral": "si",
            "SinhIntegral": "shi",
        }.get(op)
        if not fn:
            raise Obstruction("no analytic enclosure for " + op)
        v = getattr(a, fn)()
    if not v.is_finite():
        raise ValueError("nonfinite enclosure for " + op)
    return v


def cover_tube(f, F, z, env):
    cover_segment(f, F, acb(z.real), z, env)


def cover_segment(f, F, start, end, env):
    # Convex hulls of paired real/imaginary intervals contain the swept
    # stencil. Adjacent boxes overlap, including their common midpoint.
    def cover(a, b, depth=0):
        local = {**env, "x": acb(a.real.union(b.real), a.imag.union(b.imag))}
        try:
            for expr in (f, F):
                analytic(expr, local)
        except Obstruction:
            raise
        except ValueError:
            if depth == 8:
                raise
            mid = (a + b) / 2
            cover(a, mid, depth + 1)
            cover(mid, b, depth + 1)

    cover(start, end)


def cover_square_root_quotient(f, candidate, start, end, env):
    # For q = sqrt(b T^(2n))/T^n, q²=b. At regular ends q is
    # locally constant, even when the principal sign differs between ends.
    if not (
        isinstance(f, list)
        and len(f) == 3
        and f[0] == "Power"
        and f[2] == ["Divide", 1, 2]
        and isinstance(f[1], list)
        and len(f[1]) == 3
        and f[1][0] == "Multiply"
    ):
        raise Obstruction("expected a scaled even power under the square root")
    _, b, power = f[1]
    if (
        depends(b)
        or not isinstance(power, list)
        or len(power) != 3
        or power[0] != "Power"
        or not isinstance(power[2], int)
        or power[2] <= 0
        or power[2] % 2
    ):
        raise Obstruction("square of quotient must be constant")
    if (
        not isinstance(candidate, list)
        or len(candidate) != 3
        or candidate[0] != "Multiply"
    ):
        raise Obstruction("missing square-root quotient")
    factor, reduced = candidate[1:]
    base = ["Power", power[1], power[2] // 2]
    for point in (start, end):
        local = {**env, "x": point}
        leaf = factor
        while isinstance(leaf, list) and leaf[0] == "Which":
            for guard, body in zip(leaf[1::2], leaf[2::2], strict=True):
                if predicate(guard, local):
                    leaf = body
                    break
            else:
                raise Obstruction("missing square-root branch")
        if leaf != ["Divide", f, base] or analytic(leaf, local).contains(0):
            raise ValueError("the literal nonzero square-root quotient is required")
    cover_segment(base, reduced, start, end, env)


def cover_additive_log_segment(f, candidate, start, end, env):
    # Choose only parameter-dependent branches while decomposing the answer.
    # An x-dependent selector stays inside an ordinary analytic term.
    def selected(e):
        while isinstance(e, list) and e[0] == "Which":
            for guard, body in zip(e[1::2], e[2::2], strict=True):
                if depends(guard):
                    return e
                if predicate(guard, env):
                    e = body
                    break
            else:
                raise Obstruction("missing parameter branch")
        return e

    def constant(e):
        e = selected(e)
        if not depends(e):
            return True
        if not isinstance(e, list):
            return False
        op, *args = e
        if op == "Multiply" and len(args) == 2:
            for a, b in (args, reversed(args)):
                if b == ["Power", a, -1]:
                    return True  # Full uncancelled expression checked along the path.
        if op == "Power" and not depends(args[1]) and analytic(args[1], env).is_zero():
            return True
        return op in ("Add", "Subtract", "Negate", "Multiply", "Divide") and all(
            constant(a) for a in args
        )

    def powers(e, sign, slots):
        e = selected(e)
        if not depends(e):
            return
        if isinstance(e, list):
            op, *args = e
            if op in ("Multiply", "Divide") and len(args) == 2:
                powers(args[0], sign, slots)
                powers(args[1], sign if op == "Multiply" else -sign, slots)
                return
            if op == "Power" and not depends(args[1]):
                exponent = integer(analytic(args[1], env))
                if exponent is not None:
                    powers(args[0], sign * exponent, slots)
                    return
        # Input atoms are JSON lists, identifiers and exact integer literals.
        key = repr(e)
        slots[key] = slots.get(key, 0) + sign

    def gauss_log(cofactor, g):
        if not isinstance(g, list) or g[0] != "Hypergeometric2F1":
            return False
        a, b, c, z = g[1:]
        if any(depends(q) for q in (a, b, c)):
            return False
        a, n, c = (integer(analytic(q, env)) for q in (a, b, c))
        if a != 1 or n is None or not 1 <= n <= 32 or c != n + 1:
            return False
        # z^n 2F1(1,n;n+1;z)/n = -log(1-z) - sum(z^j/j, j=1..n-1).
        # The Taylor coefficients give this identity near zero and analytic
        # continuation gives its principal determination away from [1,+inf).
        slots = {}
        powers(cofactor, 1, slots)
        powers(z, -n, slots)
        if any(slots.values()):
            return False
        regular.extend([cofactor, ["Divide", 1, z]])
        arguments.append(["Subtract", 1, z])
        return True

    regular = []
    arguments = []

    def terms(e):
        e = selected(e)
        if isinstance(e, list):
            op, *args = e
            if op == "LaurentPoleSum" and len(args) == 3:
                # The only multivalued terms are logs with residues constant
                # in x. Check the original denominator along the entire path
                # and the actual principal value at each endpoint.
                from laurent_poles import coefficient_list

                fixed = {name: value for name, value in env.items() if name != "x"}
                coefficient_list(args[0], fixed)
                denominator = coefficient_list(args[1], fixed)
                if not denominator:
                    raise Obstruction("identically zero pole polynomial")
                z = args[2]
                poly = 0
                for c in reversed(denominator):
                    q = ["Divide", int(c.p), int(c.q)]
                    poly = q if poly == 0 else ["Add", ["Multiply", poly, z], q]
                regular.append(z)
                arguments.append(poly)
                return
            if op == "Ln":
                arguments.append(args[0])
                return
            if op in ("Add", "Subtract", "Negate"):
                for a in args:
                    terms(a)
                return
            if op == "Multiply" and len(args) == 2:
                for a, b in (args, reversed(args)):
                    if gauss_log(a, b):
                        return
                    if constant(a):
                        regular.append(a)
                        terms(b)
                        return
            if op == "Divide" and constant(args[1]):
                regular.append(["Divide", 1, args[1]])
                terms(args[0])
                return
        regular.append(e)

    terms(candidate)
    if not arguments:
        raise Obstruction("no additive logarithms with constant multipliers")
    for point in (start, end):
        analytic(candidate, {**env, "x": point})
    for u in arguments:
        regular.append(["Divide", 1, u])
    # Each leaf must enclose a finite holomorphic value, even if another
    # leaf cancels it in the sum. This also keeps pre-cancellation holes.
    cover_segment(f, ["Add", *regular], start, end, env)


def cover_log_derivative_tube(f, candidate, argument, z, env):
    literal = ["Ln", argument]
    if candidate != literal:
        if (
            not isinstance(candidate, list)
            or len(candidate) != 3
            or candidate[0] != "Multiply"
        ):
            raise Obstruction("expected a scalar multiple of the submitted logarithm")
        factors = candidate[1:]
        if literal not in factors:
            raise Obstruction("logarithm argument differs from the submitted one")
        literal_rational(factors[1 - factors.index(literal)])
    # At both ends the submitted determination itself must be analytic.
    for point in (acb(z.real), z):
        analytic(candidate, {**env, "x": point})
    cover_tube(f, ["Divide", 1, argument], z, env)
