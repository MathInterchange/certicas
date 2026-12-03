import unittest
from flint import acb, arb
from primitive_tube import analytic

class RootSumTests(unittest.TestCase):
    def test_isolated_roots_and_constant_coefficients(self):
        q = ["List", 1, 0, 1]
        f = ["RootSum", q, ["Function", ["Power", "r", 2], "r"]]
        self.assertTrue(analytic(f, {}).contains(-2))
        with self.assertRaises(ValueError):
            analytic(["RootSum", ["List", 0, 0, 1], f[2]], {})
        with self.assertRaises(ValueError):
            analytic(["RootSum", ["List", "x", 1], f[2]], {"x": acb(1)})
