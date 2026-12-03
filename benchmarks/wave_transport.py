"""Numerical evaluation of a submitted triangular Taylor system using Arb."""

import functools
import json
import sys
from flint import acb, acb_series, arb, ctx, fmpq, fmpq_mpoly_ctx, fmpq_poly


def arithmetic(op, xs):
    a = xs[0]
    if op == "Im":
        return acb(a.imag)
    if op == "Re":
        return acb(a.real)
    if op == "Equal":
        return (a - xs[1]).is_zero()
    if op == "Less":
        return a.real < xs[1].real
    if op == "Greater":
        return a.real > xs[1].real
    if op == "And":
        return all(xs)
    if op == "Which":
        return xs[1] if a else xs[3]
    if op == "Exp":
        return a.exp()
    if op == "Ln":
        if isinstance(a, acb) and a.imag.contains(0) and not a.real > 0:
            return acb("nan")
        return a.log()
    if op == "Negate":
        return -a
    if op == "Sqrt":
        return a.sqrt()
    if op == "Add":
        return a + xs[1]
    if op == "Subtract":
        return a - xs[1]
    if op == "Multiply":
        return a * xs[1]
    if op == "Divide":
        return a / xs[1]
    if op == "Power":
        b = xs[1]
        if isinstance(b, acb) and b.imag.is_zero() and b.real.is_integer():
            b = int(b.real.unique_fmpz())
        return a**b
    if isinstance(a, acb_series) and op in ("Sin", "Cos", "Sec", "Csc", "Cot"):
        # Exponentials preserve the working precision at complex Taylor centres.
        i = acb(0, 1)
        v = (i * a).exp()
        sine = (v - 1 / v) / (2 * i)
        cosine = (v + 1 / v) / 2
        if op == "Sin":
            return sine
        if op == "Cos":
            return cosine
        if op == "Csc":
            return 1 / sine
        if op == "Sec":
            return 1 / cosine
        return cosine / sine
    if op in ("Sinh", "Cosh", "Tanh", "Sech", "Csch", "Coth"):
        if isinstance(a, acb_series):
            v = a.exp()
            sine = (v - 1 / v) / 2
            cosine = (v + 1 / v) / 2
            if op == "Sinh":
                return sine
            if op == "Cosh":
                return cosine
            if op == "Tanh":
                return sine / cosine
            if op == "Sech":
                return 1 / cosine
            if op == "Csch":
                return 1 / sine
            return cosine / sine
        if op == "Sinh":
            return a.sinh()
        if op == "Cosh":
            return a.cosh()
        if op == "Tanh":
            return a.tanh()
        if op == "Sech":
            return 1 / a.cosh()
        if op == "Csch":
            return 1 / a.sinh()
        return a.cosh() / a.sinh()
    reciprocal = {
        "Arcsec": "Arccos",
        "Arccsc": "Arcsin",
        "Arccot": "Arctan",
        "Arcsech": "Arccosh",
        "Arccsch": "Arcsinh",
        "Arccoth": "Arctanh",
    }
    if op in reciprocal:
        return arithmetic(reciprocal[op], [1 / a])
    inverse = {
        "Arcsin": "asin",
        "Arccos": "acos",
        "Arctan": "atan",
        "Arcsinh": "asinh",
        "Arccosh": "acosh",
        "Arctanh": "atanh",
    }
    if op in inverse:
        if a.imag.is_zero():
            t = a.real
            on_real_branch = (
                op in ("Arctan", "Arcsinh")
                or (op in ("Arcsin", "Arccos", "Arctanh") and -1 < t < 1)
                or (op == "Arccosh" and t > 1)
            )
            if on_real_branch:
                return acb(getattr(t, inverse[op])())
        return getattr(a, inverse[op])()
    if op == "Sin":
        return a.sin()
    if op == "Cos":
        return a.cos()
    if op == "Tan":
        return a.tan()
    if op == "Sec":
        return 1 / a.cos()
    if op == "Csc":
        return 1 / a.sin()
    if op == "Cot":
        return a.cos() / a.sin()
    raise ValueError(f"Unknown wave arithmetic {op}")


def contains(expr, token):
    return (
        any(contains(v, token) for v in expr)
        if isinstance(expr, list)
        else expr == token
    )


def specialize_orders(e, params):
    if not isinstance(e, list):
        return e
    if e[0] in ("IfPositive", "IfPositiveInteger"):
        order = exact(e[1], params)
        use_positive = order > 0 and (e[0] == "IfPositive" or order.denominator == 1)
        branch = e[2] if use_positive else e[3]
        return specialize_orders(branch, params)
    return [e[0], *(specialize_orders(arg, params) for arg in e[1:])]


def compile_expr(e, params):
    # Evaluate each distinct subexpression once per disk or Taylor centre.
    slots = {}
    code = []

    def visit(v):
        key = json.dumps(v)
        if key in slots:
            return slots[key]
        if v == "True":
            item = ("constant", True)
        elif v == "x":
            item = ("x", None)
        elif isinstance(v, (int, str)):
            item = ("constant", acb(v if isinstance(v, int) else params[v]))
        else:
            args = [visit(a) for a in v[1:]]
            if all(code[i][0] == "constant" for i in args):
                item = ("constant", arithmetic(v[0], [code[i][1] for i in args]))
            else:
                item = (v[0], args)
        slots[key] = len(code)
        code.append(item)
        return slots[key]

    visit(specialize_orders(e, params))

    def evaluate(x):
        values = []
        for op, args in code:
            values.append(
                x
                if op == "x"
                else args
                if op == "constant"
                else arithmetic(op, [values[i] for i in args])
            )
        return values[-1]

    return evaluate


def exact(e, params, x=0):
    if isinstance(e, int):
        return fmpq(e)
    if e == "x":
        return fmpq(x)
    if isinstance(e, str):
        return fmpq(*params[e].as_integer_ratio())
    return arithmetic(e[0], [exact(v, params, x) for v in e[1:]])


class MixedDivisor(ValueError):
    """Both the independent variable and its wave occur in a divisor."""


def fraction(e, params, wave, at_pi=False):
    """Polynomial pair after t=tan(theta/2), or in x for algebraic cuts."""
    T = fmpq_poly([0, 1])
    one = fmpq_poly([1])
    if e == "x":
        if wave:
            raise MixedDivisor("Mixed time and wave divisor")
        return T, one
    if not isinstance(e, list):
        return one * exact(e, params), one
    op = e[0]
    if op in ("Sinh", "Cosh"):
        return (T * T - one if op == "Sinh" else T * T + one), 2 * T
    if op in ("Sin", "Cos"):
        if at_pi:
            return (one * (0 if op == "Sin" else -1), one)
        return (2 * T if op == "Sin" else one - T * T), one + T * T
    a, b = fraction(e[1], params, wave, at_pi)
    if op == "Negate":
        return -a, b
    if op == "Power":
        k = int(exact(e[2], params))
        return (a**k, b**k) if k >= 0 else (b**-k, a**-k)
    c, d = fraction(e[2], params, wave, at_pi)
    if op == "Add":
        return a * d + b * c, b * d
    if op == "Subtract":
        return a * d - b * c, b * d
    if op == "Multiply":
        return a * c, b * d
    if op == "Divide":
        return a * d, b * c
    raise ValueError(op)


def verify_mixed_divisors(mixed, isolated, phase, params):
    # Prove in a free polynomial ring that every zero of an expanded mixed
    # divisor belongs to one of the already isolated factors.
    ring = fmpq_mpoly_ctx.get(("x", "s", "c", "sh", "ch"))
    x, sine, cosine, sinh, cosh = ring.gens()
    waves = {"Sin": sine, "Cos": cosine, "Sinh": sinh, "Cosh": cosh}

    def polynomial(e):
        if e == "x":
            return x
        if not isinstance(e, list):
            return ring.constant(exact(e, params))
        op = e[0]
        if op in waves and e[1] == phase:
            return waves[op]
        if op == "Power" and isinstance(e[2], int) and e[2] >= 0:
            return polynomial(e[1]) ** e[2]
        if op == "Divide" and all(isinstance(v, int) for v in e[1:]):
            return ring.constant(fmpq(*e[1:]))
        if op in ("Add", "Subtract", "Negate", "Multiply"):
            return arithmetic(op, [polynomial(v) for v in e[1:]])
        raise MixedDivisor("Mixed divisor has a non-polynomial coefficient")

    factors = []
    for expr in isolated:
        factor = polynomial(expr)
        if not factor.is_constant():
            factors.append(factor)
    for expr in mixed:
        rest = polynomial(expr)
        if rest.is_zero():
            raise MixedDivisor("Mixed divisor vanishes identically")
        for factor in factors:
            while not rest.is_constant():
                quotient, remainder = divmod(rest, factor)
                if not remainder.is_zero():
                    break
                rest = quotient
        if not rest.is_constant():
            raise MixedDivisor("Mixed divisor has an unisolated factor")


class WaveChart:
    def __init__(self, phase, poles, branches, params):
        poles = specialize_orders(poles, params)
        self.offset = exact(phase, params)
        self.speed = exact(phase, params, 1) - self.offset
        self.roots = []
        self.angles = []
        self.poles = [compile_expr(p, params) for p in poles[1:]]
        self.principal = [
            compile_expr(b, params)
            for _, b, p in branches[1:]
            if exact(p, params).denominator != 1
        ]
        isolated, mixed = [], []
        for pole in poles[1:]:
            circular = any(contains(pole, head) for head in ("Sin", "Cos"))
            hyperbolic = any(contains(pole, head) for head in ("Sinh", "Cosh"))
            if (circular or hyperbolic) and not self.speed:
                if compile_expr(pole, params)(acb(0)).contains(0):
                    raise ValueError("Stationary pole")
                continue
            try:
                poly, _ = fraction(pole, params, circular or hyperbolic)
            except MixedDivisor:
                mixed.append(pole)
                continue
            isolated.append(pole)
            if not poly:
                raise ValueError("Singular parameter specialization")
            if circular and not fraction(pole, params, True, True)[0]:
                self.angles.append(arb.pi())
            for root, _ in poly.complex_roots():
                if root.imag.is_zero():
                    if circular:
                        self.angles.append(2 * root.real.atan())
                    elif hyperbolic:
                        if root.real > 0:
                            self.roots.append(
                                (root.real.log() - self.offset) / self.speed
                            )
                        elif root.real.contains(0) and not root.real.is_zero():
                            raise ValueError("Unseparated exponential root")
                    else:
                        self.roots.append(root.real)
                elif root.imag.contains(0):
                    raise ValueError("Unseparated algebraic root")

        if mixed:
            verify_mixed_divisors(mixed, isolated, phase, params)

    def anchor(self, x):
        candidates = self.roots.copy()
        for angle in self.angles:
            turns = (self.offset + self.speed * x - angle) / (2 * arb.pi())
            # Retain neighbours on both sides even when rounding straddles a period.
            k = int(turns.mid().floor().unique_fmpz())
            for j in range(k - 1, k + 3):
                candidates.append((angle + 2 * j * arb.pi() - self.offset) / self.speed)
        left = right = None
        for root in candidates:
            if root < x:
                left = root if left is None else left.max(root)
            elif root > x:
                right = root if right is None else right.min(root)
            else:
                raise ValueError("Stencil touches a real chart boundary")
        if left is None:
            return arb(0) if right is None else right - 1
        return left + 1 if right is None else (left + right) / 2

    def covers(self, z):
        anchor = self.anchor(z.real)
        if z.imag.is_zero():
            return anchor
        if z.imag.contains(0):
            raise ValueError("Ambiguous real/complex chart")
        for fn in self.principal:
            a = fn(z)
            if not a.is_finite() or (a.imag.contains(0) and not a.real > 0):
                raise ValueError("Endpoint principal power meets its cut")

        def vertical(a, b, depth=0):
            box = acb(z.real, a.union(b))
            if all((v := p(box)).is_finite() and not v.contains(0) for p in self.poles):
                return
            if depth == 15:
                raise ValueError("Vertical path may meet a pole")
            mid = (a + b) / 2
            vertical(a, mid, depth + 1)
            vertical(mid, b, depth + 1)

        vertical(arb(0), z.imag)
        return anchor


def real_terminal(expr, params):
    """Continue the submitted terminal powers from each real sign interval.

    For validated connection integrals, analytic=True requires a holomorphic
    extension to the whole requested disk. Pointwise bounds suffice when False.
    """
    expr = specialize_orders(expr, params)

    def absolute_on_real(t, analytic):
        if t.real > 0:
            return t
        if t.real < 0:
            return -t
        if analytic or not t.imag.is_zero():
            return acb("nan")
        return acb(abs(t.real))

    def visit(e):
        if not isinstance(e, list):
            value = compile_expr(e, params)
            return lambda x, analytic: value(x)
        op = e[0]
        if op in ("Multiply", "Divide"):
            left, right = [visit(a) for a in e[1:]]
            if op == "Multiply":
                return lambda x, analytic: left(x, analytic) * right(x, analytic)
            return lambda x, analytic: left(x, analytic) / right(x, analytic)
        if op == "Which":
            test = e[1]
            if not (
                e[2:] == [-1, "True", 1]
                and test[0] == "And"
                and test[1] == ["Equal", ["Im", "x"], 0]
                and [test[2][0], test[3][0]] == ["Less", "Greater"]
                and test[2][1][0] == test[3][1][0] == "Re"
                and test[2][2] == test[3][2] == 0
            ):
                raise ValueError("Unsupported real boundary multiplier")
            cosine, sine = [compile_expr(test[i][1][1], params) for i in [2, 3]]

            def sign(x, analytic):
                c, s = cosine(x).real, sine(x).real
                if c < 0 and s > 0:
                    return -1
                if c > 0 or s < 0:
                    return 1
                return acb("nan") if analytic else acb(arb(0, 1))

            return sign
        if op not in ("Power", "Sqrt"):
            raise ValueError("Unsupported powered terminal")
        base = compile_expr(e[1], params)
        order = fmpq(1, 2) if op == "Sqrt" else exact(e[2], params)
        if order.denominator == 1:
            return lambda x, analytic: base(x) ** int(order)
        # On the real line sqrt(1-sech(t)^2) = |tanh(t)|. This encloses
        # the joined zero without subtracting nearly equal interval values.
        radicand = e[1]
        if (
            order == fmpq(1, 2)
            and isinstance(radicand, list)
            and radicand[:2] == ["Subtract", 1]
        ):
            square = radicand[2]
            if (
                isinstance(square, list)
                and len(square) == 3
                and square[0] == "Power"
                and square[2] == 2
                and isinstance(square[1], list)
                and square[1][0] == "Sech"
            ):
                signed = compile_expr(["Tanh", square[1][1]], params)

                return lambda x, analytic: absolute_on_real(signed(x), analytic)
        # 1 ± sec(t) equals ±2 times the square of a half-angle wave
        # divided by cos(t). Isolate its absolute value at a joined zero.
        if (
            order == fmpq(1, 2)
            and isinstance(radicand, list)
            and len(radicand) == 3
            and radicand[0] in ("Add", "Subtract")
        ):
            head, coefficient, product = radicand
            if (
                not contains(coefficient, "x")
                and isinstance(product, list)
                and len(product) == 3
                and product[0] == "Multiply"
            ):
                for factor, wave in (product[1:], product[1:][::-1]):
                    if (
                        factor != coefficient
                        or not isinstance(wave, list)
                        or len(wave) != 2
                        or wave[0] != "Sec"
                    ):
                        continue
                    angle = wave[1]
                    plus = head == "Add"
                    signed = compile_expr(
                        ["Cos" if plus else "Sin", ["Divide", angle, 2]], params
                    )
                    smooth = visit(
                        [
                            "Sqrt",
                            [
                                "Divide",
                                ["Multiply", 2 if plus else -2, coefficient],
                                ["Cos", angle],
                            ],
                        ]
                    )
                    return lambda x, analytic: (
                        absolute_on_real(signed(x), analytic) * smooth(x, analytic)
                    )
        exponent = acb(order)
        upper_lip = acb(0, arb.pi() * order).exp()

        def value(x, analytic):
            b = base(x)
            if b.real > 0:
                return b.pow(exponent, analytic=True)
            if b.real < 0:
                return upper_lip * (-b).pow(exponent, analytic=True)
            if analytic or order < 0 or not b.is_finite():
                return acb("nan")
            radius = b.abs_upper() ** arb(order)
            return acb(arb(0, radius), arb(0, radius))

        return value

    return visit(expr)


class TaylorTransport:
    def __init__(self, expr, params):
        _, phase, poles, branches, P, R, initial, var, *component = expr
        if var != "x":
            raise ValueError("Expected wave coordinate x")
        self.chart = WaveChart(phase, poles, branches, params)
        if len(component) > 1:
            raise ValueError("Invalid source-component specification")
        self.source = (
            WaveChart(phase, component[0], ["List"], params) if component else None
        )
        self.on_axis = real_terminal(initial, params) if component else None
        self.connections = []
        self.knots = []
        self.P, self.R, self.initial = [
            compile_expr(e, params) for e in (P, R, initial)
        ]

    def step(self, position, delta, depth=0):
        """Compute the unit-initial-value transfer and its primitive increment."""
        if delta.is_zero():
            return acb(1), acb(0)
        # On |t|<=2 enclose the coefficient functions at position+t*delta.
        rad = 2 * delta.abs_upper()
        disk = position + acb(arb(0, rad), arb(0, rad))
        rate = self.R(disk) * delta
        amplitude = self.P(disk) * delta
        if (
            rate.is_finite()
            and amplitude.is_finite()
            and rate.abs_upper() < 2
            and amplitude.abs_upper()
            < 1024 * (1 + (self.P(position) * delta).abs_upper())
        ):
            t = acb_series([position, delta], prec=ctx.cap)
            # V(t)=exp(integral R(position+t*delta)*delta dt), V(0)=1.
            velocity = acb_series(self.R(t) * delta)
            v = velocity.integral().exp()
            integral = (v * self.P(t) * delta).integral()
            # Cauchy on radius 2 bounds both tails at t=1.
            bound = (2 * rate.abs_upper()).exp()
            error = bound * arb(2) ** (1 - ctx.cap)

            def value(series, tail):
                return sum(series.coeffs(), acb(0)) + acb(arb(0, tail), arb(0, tail))

            return value(v, error), value(integral, error * 2 * amplitude.abs_upper())
        if depth >= 20:
            raise ValueError("Taylor disk subdivision exhausted")
        h = delta / 2
        v1, g1 = self.step(position, h, depth + 1)
        v2, g2 = self.step(position + h, h, depth + 1)
        return v1 * v2, g1 + v1 * g2

    def constant_increment(self, origin, anchor):
        # The limit difference is evaluated only between real anchors or at
        # an admitted zero. Both endpoints belong to one source component.
        if (anchor - origin).is_zero():
            return acb(0)

        def density(t, analytic):
            return self.P(t) * self.on_axis(t, analytic)

        if (anchor - origin).abs_upper() < arb("1e-24"):
            value = (anchor - origin) * density(acb(origin.union(anchor)), False)
        else:
            value = acb.integral(
                density, origin, anchor, abs_tol=1e-18, rel_tol=1e-18, eval_limit=20000
            )
        if not value.is_finite():
            raise ValueError("Could not enclose a real connection constant")
        return value

    def connection(self, origin, anchor):
        for previous, value in self.connections:
            try:
                self.chart.anchor(previous.union(anchor))
            except ValueError:
                continue
            return value
        value = self.constant_increment(origin, anchor)
        self.connections.append((anchor, value))
        return value

    def __call__(self, z):
        origin = self.source.anchor(z.real) if self.source else None
        try:
            anchor = self.chart.covers(z)
        except ValueError:
            if origin is None or not z.imag.is_zero():
                raise
            return self.rounded(self.constant_increment(origin, z.real))
        correction = self.connection(origin, anchor) if origin is not None else acb(0)
        v, g = self.step(z, acb(0, -z.imag))
        neighbour, tail = anchor, acb(0)
        for previous, saved in self.knots:
            if abs(previous - z.real) >= abs(neighbour - z.real):
                continue
            try:
                self.chart.anchor(previous.union(z.real))
            except ValueError:
                continue
            neighbour, tail = previous, saved
        factor, inc = self.step(acb(z.real), neighbour - z.real)
        inc += factor * tail
        if not any((at - z.real).is_zero() for at, _ in self.knots):
            self.knots.append((z.real, inc))
        result = correction - self.initial(z) * (g + v * inc)
        return self.rounded(result)

    @staticmethod
    def rounded(result):
        if not result.is_finite() or result.rad() > arb("1e-12") * (
            1 + result.abs_lower()
        ):
            raise ValueError("Taylor enclosure exceeds numerical tolerance")
        return complex(result)


def serve():
    ctx.prec = 192
    ctx.cap = 88
    expr = json.loads(sys.stdin.readline())

    @functools.lru_cache(maxsize=4)
    def build(params):
        values = dict(params)

        def program(e):
            if e[0] == "Apply":
                if e[1][0] != "Function" or e[1][2] != "x":
                    raise ValueError("Invalid inverse-angle binding")
                inner = TaylorTransport(e[1][1], values)
                coordinate = compile_expr(e[2], values)
                return lambda x: inner(coordinate(x))
            if e[0] == "Which":
                test = e[1]
                if not (
                    e[3] == "True"
                    and test[0] == "Less"
                    and test[2] == 1
                    and test[1][0] == "Abs"
                    and test[1][1][0] == "Re"
                ):
                    raise ValueError("Invalid inverse-angle strip")
                arg = compile_expr(test[1][1][1], values)
                central, exterior = program(e[2]), program(e[4])

                def dispatch(x):
                    projection = abs(arg(x).real)
                    if projection < 1:
                        return central(x)
                    if projection > 1:
                        return exterior(x)
                    raise ValueError("Inverse-angle chart interface")

                return dispatch
            return TaylorTransport(e, values)

        return program(expr)

    for line in sys.stdin:
        try:
            point = json.loads(line)
            z = point.pop("x")
            a = build(tuple(sorted(point.items())))(acb(*z))
            print(a.real, a.imag, flush=True)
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
