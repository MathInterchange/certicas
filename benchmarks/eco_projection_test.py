"""Check the signs in the Newton projection against four explicit choices."""

import importlib.util
import unittest
from pathlib import Path

path = Path(__file__).with_name("eco-elimination.py")
spec = importlib.util.spec_from_file_location("eco_elimination", path)
eco = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eco)


class EcoProjectionTest(unittest.TestCase):
    def test_middle_and_endpoint_coordinates(self):
        # z²+2z+3 splits into two distinct roots modulo 17.
        p, s = 17, 3
        roots = [r for r in range(p) if (r * r + 2 * r + 3) % p == 0]
        self.assertEqual(len(roots), 2)
        projections = eco.components(s, p)
        for mask in range(4):
            chosen = [r for j, r in enumerate(roots) if mask >> j & 1]
            t = -1
            for r in chosen:
                t = t * r * r % p
            x0 = 1 + sum(r - pow(r, -1, p) for r in chosen)
            M, N = projections[len(chosen)]

            def at(coeff):
                v = 0
                for c in coeff:
                    v = (t * v + c) % p
                return v

            self.assertEqual(at(M), 0)
            derivative = [(len(M) - 1 - i) * c for i, c in enumerate(M[:-1])]
            self.assertEqual(at(N), s * x0 * at(derivative) % p)
