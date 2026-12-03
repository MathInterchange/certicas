import unittest
from flint import acb, ctx
from triangular_holonomic import value


class HolonomicTest(unittest.TestCase):
    def test_constant_and_gaussian_systems(self):
        ctx.prec = 160
        a, b = acb(0.125), acb(0.55, 0.12)
        self.assertTrue(
            value([acb(0)], [acb(1)], [acb(0)], a, b, acb(1), acb(0)).overlaps(b - a)
        )

        def primitive(z):
            return z * z.erf() + (-z * z).exp() / acb.pi().sqrt()

        self.assertTrue(
            value(
                [acb(0)],
                [acb(1)],
                [acb(0), acb(-2)],
                a,
                b,
                a.erf(),
                2 * (-a * a).exp() / acb.pi().sqrt(),
            ).overlaps(primitive(b) - primitive(a))
        )
