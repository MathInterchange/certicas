import unittest
from flint import acb, ctx
from lauricella_series import fd


class EulerMomentTest(unittest.TestCase):
    def test_gauss_reduction_in_and_beyond_the_disk(self):
        ctx.prec = 180
        for z in (acb(0.3, 0.1), acb(-3, 0.1), acb(0.85)):
            y = fd([acb(1), acb(0)], acb(2), [z, acb(0.1)])
            self.assertTrue(y.overlaps(-(1 - z).log() / z))
            y = fd([acb(0.5)], acb(1.5), [z])
            self.assertTrue(y.overlaps(z.hypgeom_2f1(1, 0.5, 1.5)))

    def test_confluent_moments(self):
        for L in (acb(2), acb(20, 0.5)):
            self.assertTrue(fd([], acb(2), [], L).overlaps((L.exp() - 1) / L))
        q = acb(0.4, 0.1)
        self.assertTrue(fd([], acb(2), [], 0, q).overlaps(q.hypgeom_1f1(0.5, 1.5)))

    def test_cuts(self):
        with self.assertRaises(ValueError):
            fd([acb(1)], acb(2), [acb(1.01)])


if __name__ == "__main__":
    unittest.main()
