import unittest
from flint import acb, ctx
from primitive_tube import analytic


class HurwitzTail(unittest.TestCase):
    def test_derivative_and_disk(self):
        j = "k"
        t = ["Multiply", ["Multiply", ["Divide", ["Add", j, 3], j],
            ["HurwitzZeta", ["Add", j, 4], 1]], ["Power", ["Negate", "x"], j]]
        tail = ["Sum", t, ["Limits", j, 1, "PositiveInfinity"]]
        with ctx.workprec(192):
            def value(x):
                return (-acb(2).zeta() / (2*x*x) + 2*acb(3).zeta()/x
                        + 3*acb(4).zeta()*x.log() + analytic(tail, {"x": x}))
            x, h = acb(1)/4, acb(2)**-40
            derivative = (value(x+h)-value(x-h))/(2*h)
            self.assertLess(abs(derivative - acb(2).zeta(1+x)/x**3), 1e-17)
            with self.assertRaises(ValueError):
                value(acb(1))
            t[1][1][1][2] = 4
            with self.assertRaises(ValueError):
                value(x)

    def test_gauss_lerch_value_on_unit_circle(self):
        with ctx.workprec(192):
            s = ["Divide", 2, ["Multiply", 1, "ImaginaryUnit"]]
            z = ["Exp", ["Multiply", "ImaginaryUnit", "x"]]
            hg = ["Hypergeometric2F1", 1, s, ["Add", 1, s], z]
            env = {"x": acb(1)/2}
            v = analytic(hg, env)
            t = analytic(s, env)
            expected = t * analytic(z, env).lerch_phi(1, t)
            from zero_balanced_gauss import value
            self.assertTrue(value(t, analytic(z, env)).overlaps(expected))
            self.assertTrue(v.overlaps(expected))
            self.assertLess(v.rad(), 1e-20)

    def test_continuation_across_disks_and_on_separate_real_components(self):
        from zeta_laurent_tail import continued
        with ctx.workprec(192):
            for a,b,x in [(1,2,7),(-1,2,3),(-1,2,-0.75),(-1.25,1,-2),(2,-3,1.5)]:
                a,b,x = map(acb,(a,b,x))
                h = acb(2)**-42
                slope = (continued(a,b,x+h)-continued(a,b,x-h))/(2*h)
                self.assertLess(abs(slope-acb(2).zeta(a+b*x)/x**3),1e-17)
            with self.assertRaises(ValueError):
                continued(acb(-2),acb(1),acb(1))
            with self.assertRaises(ValueError):
                continued(acb(3),acb(1),acb(0))
