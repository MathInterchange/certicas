import unittest
from flint import acb, arb
from primitive_tube import analytic

class SpecialIntervalTests(unittest.TestCase):
    def test_defining_values(self):
        for op in ("EllipticF", "EllipticE"):
            self.assertTrue(analytic([op, ["Divide", 1, 2], 0], {}).contains(0.5))
        self.assertTrue(analytic(["Polygamma", 1, 1], {}).overlaps(acb(arb.pi()**2/6)))
        pfq = ["HypergeometricPFQ", ["List", 1], ["List"], ["Divide", 1, 4]]
        self.assertTrue(analytic(pfq, {}).overlaps(acb(4)/3))
        with self.assertRaises(ValueError):
            analytic(["HypergeometricPFQ", ["List", 1], ["List"], 2], {})
