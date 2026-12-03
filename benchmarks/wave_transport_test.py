"""Regression tests for real components, complex cuts and Taylor re-centring."""

import unittest
from flint import acb, arb, ctx
from wave_transport import TaylorTransport, WaveChart, real_terminal


class WaveCharts(unittest.TestCase):
    def setUp(self):
        ctx.prec = 192
        ctx.cap = 88

    def test_half_angle_connection_through_a_secant_double_zero(self):
        for head, center in [("Subtract", arb(0)), ("Add", arb.pi())]:
            expr = ["Sqrt", [head, 3, ["Multiply", 3, ["Sec", "x"]]]]
            terminal = real_terminal(expr, {})
            box = acb(center + arb(0, arb("1e-10")))
            bound = terminal(box, False)
            self.assertTrue(bound.contains(0))
            self.assertLess(float(bound.abs_upper()), 1e-9)
            self.assertFalse(terminal(box, True).is_finite())
            for sign in (-1, 1):
                x = acb(center + sign * arb("0.125"))
                direct = 3 / x.cos()
                expected = (3 + direct if head == "Add" else 3 - direct).sqrt()
                self.assertTrue(terminal(x, False).overlaps(expected))

    def test_components_across_a_double_zero_and_a_tangent_pole(self):
        chart = WaveChart(
            "x", ["List", ["Add", 1, ["Cos", "x"]], ["Cos", "x"]], ["List"], {}
        )
        self.assertTrue(chart.anchor(arb(0)).contains(0))
        left = chart.anchor(arb(2))
        right = chart.anchor(arb(4))
        self.assertTrue(left < arb.pi() and right > arb.pi())
        with self.assertRaises(ValueError):
            chart.anchor(arb(2).union(arb(4)))

    def test_power_cut_and_vertical_pole(self):
        square = ["Add", 1, ["Power", "x", 2]]
        chart = WaveChart(
            "x", ["List", square], ["List", ["List", "x", ["Divide", 1, 2]]], {}
        )
        with self.assertRaises(ValueError):
            chart.covers(acb(0, 2))
        with self.assertRaises(ValueError):
            chart.covers(acb(-1, arb(0, 0.01)))

    def test_reverse_transport_matches_a_known_primitive(self):
        # V=(1+x²)^(-1), P=1, G=atan(x) with anchor zero.
        q = ["Add", 1, ["Power", "x", 2]]
        program = [
            "TaylorTransport",
            "x",
            ["List", q],
            ["List"],
            1,
            ["Divide", ["Multiply", -2, "x"], q],
            ["Divide", 1, q],
            "x",
        ]
        transport = TaylorTransport(program, {})
        for z in [acb(0.1), acb(0.2), acb(0.19, 0.08), acb(-0.2)]:
            self.assertLess(abs(transport(z) - complex(z.atan())), 1e-13)

    def test_parameter_specialization_joins_a_removable_zero(self):
        def choose(yes, no):
            return ["IfPositiveInteger", "m", yes, no]

        base = ["Sin", "x"]
        power = ["Power", base, "m"]
        program = [
            "TaylorTransport",
            "x",
            ["List", choose(1, base)],
            ["List", ["List", base, "m"]],
            choose(power, 1),
            choose(0, ["Multiply", "m", ["Cot", "x"]]),
            choose(1, power),
            "x",
        ]
        transport = TaylorTransport(program, {"m": 2})
        self.assertTrue(transport.chart.anchor(arb(-1).union(arb(1))).is_zero())
        for x in [-0.5, 0, 0.5]:
            z = acb(x)
            exact = z / 2 - (2 * z).sin() / 4
            self.assertLess(abs(transport(z) - complex(exact)), 1e-14)
        for exponent in [-1, 0, 0.5]:
            with self.assertRaises(ValueError):
                TaylorTransport(program, {"m": exponent}).chart.covers(acb(0))
        program[2].append(["Cos", "x"])
        with self.assertRaises(ValueError):
            TaylorTransport(program, {"m": 2}).chart.covers(acb(arb.pi() / 2))

    def test_nonintegral_power_has_one_real_constant_across_its_zero(self):
        # The real-axis principal root equals i sqrt(-x) on the negative ray.
        # The single normalized primitive is (2/3) x sqrt(x), including x=0.
        program = [
            "TaylorTransport",
            "x",
            ["List", "x"],
            ["List", ["List", "x", ["Divide", 1, 2]]],
            1,
            ["Divide", 1, ["Multiply", 2, "x"]],
            ["Sqrt", "x"],
            "x",
            ["List"],
        ]
        function = TaylorTransport(program, {})
        for point in (1, -0.5, 0, -1, 0.5):
            x = acb(point)
            self.assertLess(abs(function(x) - complex(2 * x * x.sqrt() / 3)), 1e-13)
        # A true pole divides the source even with a finite fractional zero elsewhere.
        program[2].append(["Subtract", "x", 2])
        program[8].append(["Subtract", "x", 2])
        with self.assertRaises(ValueError):
            TaylorTransport(program, {})(acb(2))

    def test_one_constant_across_consecutive_periodic_zeros(self):
        sine = ["Sin", "x"]
        square = ["Power", sine, 2]
        program = [
            "TaylorTransport",
            "x",
            ["List", sine],
            ["List", ["List", square, ["Divide", 1, 2]]],
            1,
            ["Cot", "x"],
            ["Sqrt", square],
            "x",
            ["List"],
        ]
        function = TaylorTransport(program, {})
        for k, expected in [(3, 3), (-3, -3), (2, 2), (5, 5)]:
            x = acb(arb.pi() * k / 2)
            self.assertLess(abs(function(x) - expected), 1e-12)

    def test_real_hyperbolic_root_joins_at_the_anchor(self):
        # sqrt(1-sech(x)^2) = |tanh(x)|. The normalized primitive
        # on both sides is sign(x) log(cosh(x)), with value zero at zero.
        u = ["Subtract", 1, ["Power", ["Sech", "x"], 2]]
        s, c = ["Sinh", "x"], ["Cosh", "x"]
        transport = TaylorTransport(
            [
                "TaylorTransport",
                "x",
                ["List", s, c],
                ["List", ["List", u, ["Divide", 1, 2]]],
                1,
                ["Divide", 1, ["Multiply", s, c]],
                ["Sqrt", u],
                "x",
                ["List", c],
            ],
            {},
        )
        for coordinate in (-0.57, 0, 0.21, 0.57):
            z = acb(coordinate)
            expected = z.cosh().log() * (-1 if coordinate < 0 else 1)
            self.assertLess(abs(transport(z) - complex(expected)), 1e-13)

    def test_mixed_divisor_requires_all_its_factors_to_be_isolated(self):
        # (x-2)(sinh(x)-1) is supplied expanded as well as in factors.
        sh = ["Sinh", "x"]
        a, b = ["Subtract", "x", 2], ["Subtract", sh, 1]
        expanded = [
            "Add",
            ["Subtract", ["Multiply", "x", sh], "x"],
            ["Subtract", 2, ["Multiply", 2, sh]],
        ]
        chart = WaveChart("x", ["List", a, expanded, b], ["List"], {})
        self.assertTrue(chart.anchor(arb(4)).contains(3))
        for point in (arb(2), arb(1).asinh()):
            with self.assertRaises(ValueError):
                chart.covers(acb(point))
        with self.assertRaisesRegex(ValueError, "unisolated factor"):
            WaveChart("x", ["List", a, expanded], ["List"], {})

    def test_hyperbolic_coordinate_excludes_nonpositive_exponential_roots(self):
        chart = WaveChart("x", ["List", ["Subtract", ["Cosh", "x"], 2]], ["List"], {})
        self.assertTrue(chart.anchor(arb(0)).contains(0))
        self.assertTrue(chart.anchor(arb(3)) > 2)


if __name__ == "__main__":
    unittest.main()
