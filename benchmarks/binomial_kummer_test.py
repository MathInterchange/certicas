import unittest
from flint import acb, arb, ctx
from binomial_kummer import moment


class LogMomentTests(unittest.TestCase):
    def test_derivative_and_anchor(self):
        ctx.prec = 160
        for q, p, r in ((-1, arb("0.8"), 1), (2, 2, 2), (arb("1.2"), arb("-0.4"), -1)):

            def primitive(y):
                return moment(*map(acb, (2, 1, -1, 3, 1, r, q, p, y)))

            self.assertTrue(primitive(1).contains(0))
            y = acb(0.8, 0.1)
            h = arb("0.000001")
            derivative = (primitive(y + h) - primitive(y - h)) / (2 * h)
            expected = (2 + y.log()) ** p * (3 + y**r) ** q / y
            self.assertLess((derivative - expected).abs_upper(), 1e-9)

    def test_negative_integer_order_on_both_components(self):
        for x in (0.2, 0.9):

            def primitive(y):
                return moment(*map(acb, (2, 6, 0, 7, 1, 1, 1, -3, y)))

            y = acb(x)
            h = arb("1e-6")
            approximation = (primitive(y + h) - primitive(y - h)) / (2 * h)
            self.assertLess(
                (approximation - (7 + y) * (2 + 6 * y.log()) ** -3).abs_upper(), 1e-8
            )

    def test_endpoint_and_branch_rejections(self):
        with self.assertRaises(ValueError):
            moment(*map(acb, (1, 1, 0, 1, 2, 1, -1, 1, 0.2)))
        with self.assertRaises(ValueError):
            moment(*map(acb, (-2, 1, 0, 3, 1, 1, -1, 0.3, 1)))


if __name__ == "__main__":
    unittest.main()
