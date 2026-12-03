import unittest
from flint import acb, arb, ctx
from primitive_tube import analytic
from laurent_poles import principal_parts, coefficient_list


class LaurentPoles(unittest.TestCase):
    def setUp(self):
        ctx.prec = 192

    def test_pole_collision_and_original_component_logarithm(self):
        # t/(t²−1) becomes t/t² at a=0, including cancellation.
        f = ["LaurentPoleSum", ["List", 0, 1], ["List", ["Negate", "a"], 0, 1], "x"]
        for a, t, expected in [(1, -2, arb(3).log() / 2), (0, -2, arb(2).log())]:
            self.assertTrue(analytic(f, {"x": acb(t), "a": acb(a)}).contains(expected))
        with self.assertRaises(ValueError):
            analytic(f, {"a": acb(1), "x": acb(-1)})

    def test_degree_drop_and_multiple_poles(self):
        p = [
            "LaurentPoleSum",
            ["List", 2, -2, 1],
            ["Function", ["Power", ["Subtract", "u", 1], 2], "u"],
            "x",
        ]
        for x in [-2, 2, 4]:
            want = arb(x) - 1 / arb(x - 1)
            self.assertTrue(analytic(p, {"x": acb(x)}).contains(want))
        flat = ["LaurentPoleSum", ["List", 0, 2], ["List", 1, "a"], "x"]
        self.assertTrue(analytic(flat, {"x": acb(3), "a": acb(0)}).contains(9))

    def test_coefficients_and_nonzero_denominators(self):
        with self.assertRaises(ValueError):
            coefficient_list(["Function", ["Sin", "t"], "t"], {})
        with self.assertRaises(ValueError):
            principal_parts((1,), (), ctx.prec)

    def test_derivative_of_emitted_conic_charts(self):
        import json
        import subprocess
        from pathlib import Path

        # The real-root example has discriminant 1. Both its axis intercept
        # and leading coefficient are negative, forcing the third Euler chart.
        cases = [
            (1, 1, 1, 1, "euler"),
            (1, 0, -1, 2, "euler"),
            (-1, 3, -2, 1.5, "euler"),
            (-1, 0, 4, 1, "half-angle"),
            (1, 0, 4, 1, "half-angle"),
            (0, 2, 1, 1, "euler"),
            (0, 0, 4, 1, "euler"),
            (1, 2, 1, -2, "euler"),
        ]
        script = """
import {parametricConic} from './cas/parametric-conic.ts';
const f = ['Divide',['Sqrt',['Add','c',['Multiply','x',['Add','b',['Multiply','a','x']]]]],['Add',3,'x']];
console.log(JSON.stringify(['euler','half-angle'].map(method => parametricConic(f,['a','b','c'],method).value())));
"""
        expressions = json.loads(
            subprocess.check_output(
                ["node", "--input-type=module", "-e", script],
                cwd=Path(__file__).resolve().parents[1],
                text=True,
            )
        )
        h = arb(2) ** -40
        for a, b, c, x, method in cases:
            with self.subTest(a=a, b=b, c=c, method=method):
                env = {"a": acb(a), "b": acb(b), "c": acb(c)}
                z = acb(x)
                expr = expressions[method == "half-angle"]
                left = analytic(expr, {**env, "x": z - h})
                right = analytic(expr, {**env, "x": z + h})
                expected = ((a * z + b) * z + c).sqrt() / (3 + z)
                self.assertLess(
                    abs((right - left) / (2 * h) - expected).abs_upper(), arb("1e-18")
                )

    def test_constant_residues_transport_across_a_log_cut_but_never_a_pole(self):
        from primitive_tube import cover_additive_log_segment

        f = ["Divide", 1, "x"]
        F = ["LaurentPoleSum", ["List", 1], ["List", 0, 1], "x"]
        cover_additive_log_segment(f, F, acb(-1), acb(1, 1), {})
        with self.assertRaises(ValueError):
            cover_additive_log_segment(f, F, acb(-1), acb(1), {})

    def test_exact_double_pole_with_a_trigonometric_parameter(self):
        from primitive_tube import predicate
        from parameter_monomial import equal_parameters

        params = {"r": acb("0.75"), "n": acb(1.5), "k": acb(2)}
        theta = [
            "Divide",
            ["Subtract", "Pi", ["Multiply", ["Multiply", 2, "k"], "Pi"]],
            "n",
        ]
        radius = ["Power", "r", ["Divide", 1, "n"]]
        delta = [
            "Subtract",
            ["Power", "r", ["Divide", 2, "n"]],
            ["Power", ["Multiply", radius, ["Cos", theta]], 2],
        ]
        self.assertTrue(predicate(["Equal", delta, 0], params))
        self.assertFalse(predicate(["Greater", delta, 0], params))
        self.assertFalse(equal_parameters(delta, 0, {**params, "k": acb(1)}))
        self.assertFalse(equal_parameters("x", 1, {"x": acb(1)}))
