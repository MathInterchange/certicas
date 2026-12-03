import unittest
from flint import acb, ctx
from harmonic_polylog import value


class HarmonicPolylogTest(unittest.TestCase):
    def test_shuffle_and_dilog(self):
        ctx.prec = 160
        for z in [acb(0.3), acb(0.5, 0.2)]:
            self.assertTrue(value([0, 1], z).overlaps(z.polylog(2)))
            self.assertTrue(
                (value([1, 0, 1], z) + 2 * value([0, 1, 1], z)).overlaps(
                    -(1 - z).log() * z.polylog(2)
                )
            )
        with self.assertRaises(ValueError):
            value([0, 1], acb(1))
