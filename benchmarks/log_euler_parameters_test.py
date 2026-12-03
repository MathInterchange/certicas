import unittest
from flint import acb, arb, ctx
from log_euler_parameters import value


class ParameterDerivativeTest(unittest.TestCase):
    def test_log_squared_and_mixed_directions(self):
        ctx.prec = 160
        for z in (acb(0.3, 0.1), acb(-2), acb(0.91)):
            log = (1 - z).log()
            result = value([acb(0)], [z], [(acb(2), acb(0), [acb(1)])])
            expected = (2 - (1 - z) * (log**2 - 2 * log + 2)) / z
            self.assertTrue(result.overlaps(expected))
            mixed = value(
                [acb(0)], [z], [(acb(1), acb(1), [acb(1)]), (acb(1), acb(-1), [acb(1)])]
            )
            self.assertTrue(mixed.overlaps(expected - 1))

    def test_nonintegral_order(self):
        with self.assertRaises(ValueError):
            value([acb(0)], [acb(0.2)], [(acb(0.5), acb(1), [acb(1)])])


if __name__ == "__main__":
    unittest.main()


class GroupedPolynomialTest(unittest.TestCase):
    def test_quadratic_blocks_and_interior_zero(self):
        from log_euler_parameters import polynomial_value, right_half_plane

        ctx.prec = 160
        a, b = acb(0.125), acb(0.5, 0.125)
        poly = [acb(1), acb(0), acb(1)]
        actual = polynomial_value([acb(-1)], [poly], [], a, b)
        self.assertTrue(((b - a) * actual).overlaps(b.atan() - a.atan()))
        hole = [acb(0.24), acb(-1), acb(1)]
        self.assertFalse(right_half_plane(hole, acb(0), acb(1)))
