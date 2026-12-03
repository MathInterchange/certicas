import unittest
from flint import acb, arb, ctx
from primitive_tube import (
    analytic,
    cover_tube,
    cover_segment,
    cover_square_root_quotient,
    cover_additive_log_segment,
    cover_log_derivative_tube,
)


class ComplexChart(unittest.TestCase):
    def setUp(self):
        ctx.prec = 160
        self.z = acb(arb(0.57, 0.000011), arb(0.125, 0.000011))

    def test_floor_of_affinely_scaled_real_part_selects_a_regular_strip(self):
        selector = ["Floor", ["Add", ["Divide", ["Re", "x"], "Pi"], ["Divide", 1, 2]]]
        self.assertTrue(analytic(selector, {"x": self.z}).is_zero())
        self.assertTrue((analytic(selector, {"x": self.z + arb.pi()}) - 1).is_zero())
        with self.assertRaises(ValueError):
            analytic(selector, {"x": acb(arb.pi() / 2 + arb(0, 0.001), 0.125)})

    def test_literal_branch_and_nonholomorphic_output(self):
        cover_tube(
            "x",
            ["Which", ["Greater", ["Abs", "x"], 0], ["Ln", "x"], "True", 0],
            self.z,
            {},
        )
        for v in (
            ["Abs", "x"],
            ["Ln", ["Negate", "x"]],
            ["Divide", 1, ["Subtract", "x", ["Divide", 57, 100]]],
        ):
            with self.assertRaises(ValueError):
                cover_tube("x", v, self.z, {})

    def test_additive_log_jump_requires_regular_ends_and_no_pole(self):
        # exp(30z) winds across the principal cut before reaching the endpoint.
        u = ["Exp", ["Multiply", 30, "x"]]
        with self.assertRaises(ValueError):
            cover_tube(30, ["Ln", u], self.z, {})
        cover_log_derivative_tube(30, ["Ln", u], u, self.z, {})
        with self.assertRaises(ValueError):
            cover_log_derivative_tube(30, ["Multiply", "x", ["Ln", u]], u, self.z, {})
        with self.assertRaises(ValueError):
            cover_log_derivative_tube(
                1, ["Ln", ["Negate", "x"]], ["Negate", "x"], self.z, {}
            )
        v = [
            "Subtract",
            "x",
            ["Add", ["Divide", 57, 100], ["Divide", "ImaginaryUnit", 16]],
        ]
        with self.assertRaises(ValueError):
            cover_log_derivative_tube(1, ["Ln", v], v, self.z, {})

    def test_shifted_anchor_can_avoid_an_isolated_pole(self):
        pole = ["Add", ["Divide", 57, 100], ["Divide", "ImaginaryUnit", 16]]
        f = ["Divide", 1, ["Subtract", "x", pole]]
        with self.assertRaises(ValueError):
            cover_tube(f, "x", self.z, {})
        cover_segment(f, "x", acb(self.z.real + arb(1) / 2), self.z, {})

    def test_only_additive_constant_cofactors_can_transport_a_log_jump(self):
        u = ["Exp", ["Multiply", 30, "x"]]
        log = ["Ln", u]
        v = ["Add", "x", 1]
        one = ["Multiply", v, ["Power", v, -1]]
        start = acb(self.z.real)
        cover_additive_log_segment(
            30, ["Add", 1, ["Multiply", one, log]], start, self.z, {}
        )
        for bad in (["Multiply", "x", log], ["Divide", 1, log], ["Sin", log]):
            with self.assertRaises(ValueError):
                cover_additive_log_segment(30, bad, start, self.z, {})
        p = [
            "Subtract",
            "x",
            ["Add", ["Divide", 57, 100], ["Divide", "ImaginaryUnit", 16]],
        ]
        with self.assertRaises(ValueError):
            cover_additive_log_segment(
                30,
                ["Multiply", ["Multiply", p, ["Power", p, -1]], log],
                start,
                self.z,
                {},
            )

    def test_gauss_connection_requires_the_exact_matching_power(self):
        z = ["Subtract", 1, ["Exp", ["Multiply", 30, "x"]]]
        g = ["Hypergeometric2F1", 1, 2, 3, z]
        start = acb(self.z.real)
        cover_additive_log_segment(
            1, ["Multiply", ["Power", z, 2], g], start, self.z, {}
        )
        for candidate in (
            ["Multiply", z, g],
            ["Multiply", ["Power", z, 2], ["Hypergeometric2F1", 1, 2, 4, z]],
        ):
            with self.assertRaises(ValueError):
                cover_additive_log_segment(1, candidate, start, self.z, {})

    def test_square_root_quotient_can_change_sign_at_the_endpoint(self):
        T = ["Exp", ["Multiply", 10, "x"]]
        base = ["Power", T, 2]
        f = ["Power", ["Multiply", 2, ["Power", T, 4]], ["Divide", 1, 2]]
        answer = ["Multiply", ["Divide", f, base], ["Divide", base, 20]]
        anchor = acb(self.z.real)
        with self.assertRaises(ValueError):
            cover_segment(f, answer, anchor, self.z, {})
        cover_square_root_quotient(f, answer, anchor, self.z, {})
        for denominator in (T, ["Power", T, 3]):
            with self.assertRaises(ValueError):
                cover_square_root_quotient(
                    f,
                    ["Multiply", ["Divide", f, denominator], answer[2]],
                    anchor,
                    self.z,
                    {},
                )

    def test_constant_convergent_gauss_value_at_one(self):
        parameters = [["Divide", 1, 2], 3, 4]
        self.assertTrue(
            analytic(["Hypergeometric2F1", *parameters, 1], {}).contains(arb(16) / 5)
        )
        with self.assertRaises(ValueError):
            analytic(["Hypergeometric2F1", 1, 1, 2, 1], {})
        with self.assertRaises(ValueError):
            analytic(["Hypergeometric2F1", *parameters, "x"], {"x": acb(1)})

    def test_logarithmic_sum_keeps_its_submitted_cuts(self):
        program = ["ComplexLogSum", ["List", 1, 0, 1], ["List", 1], "x"]
        cover_tube("x", program, self.z, {})
        with self.assertRaises(ValueError):
            cover_tube("x", program, acb(-1, 1.25), {})

    def test_real_pole_log_sum_preserves_the_component_left_of_a_root(self):
        # t²−1 has two distinct real roots; both displacements are negative.
        program = ["RealPoleLogSum", ["List", -1, 0, 1], ["List", 1], "x"]
        val = analytic(program, {"x": acb(-2)})
        self.assertTrue(val.contains(arb(3).log()))
        with self.assertRaises(ValueError):
            analytic(program, {"x": acb(1)})

    def test_normal_convergence_requires_the_literal_factorial_and_uniform_weight(self):
        j = "j"
        d = ["Add", 1, j]
        w = ["Which", ["Equal", d, 0], ["Ln", "x"], "True", ["Divide", 1, d]]
        mon = ["Which", ["Equal", j, 0], 1, "True", ["Power", "x", j]]
        c = ["Divide", ["Multiply", ["Power", 1, j], mon], ["Factorial", j]]
        series = ["Sum", ["Multiply", c, w], ["Limits", j, 0, "PositiveInfinity"]]
        self.assertTrue(analytic(series, {"x": acb(1)}).contains(acb(1).exp() - 1))
        from moment_majorant import sum_moment_terms

        token = sum_moment_terms.set(True)
        try:
            enclosed = analytic(series, {"x": acb(1)})
            self.assertTrue(enclosed.overlaps(acb(1).exp() - 1))
            self.assertLess(float(enclosed.real.rad()), 1e-12)
        finally:
            sum_moment_terms.reset(token)
        c[2] = 1
        with self.assertRaises(ValueError):
            analytic(series, {"x": acb(1)})


if __name__ == "__main__":
    unittest.main()
