import unittest
from flint import acb, arb, ctx
from primitive_tube import analytic
from quotient_series import quotient_value

class QuotientSeries(unittest.TestCase):
    def test_ball_contains_logarithm_and_cuts_are_refused(self):
        with ctx.workprec(160):
            args=[1,"x",["List",1],"x"]
            for x in (acb(2),acb(1,1)):
                self.assertTrue(quotient_value(args,{"x":x}).overlaps(x.log()))
            with self.assertRaises(ValueError):
                quotient_value(args,{"x":acb(-1)})
            # A disk containing a pole is inadmissible even if its midpoint is regular.
            with self.assertRaises(ValueError):
                quotient_value(args,{"x":acb(arb(0.01,0.02))},domain_only=True)

    def test_coth_trig_and_shifted_exponential_integral(self):
        with ctx.workprec(160):
            for p,q in [(["Arccot",["Coth","x"]],["Add",1,"x"]),
                        (1,["Sin",["Coth","x"]]),(["ExpIntegralE",2,"x"],"x")]:
                args=[p,q,["List",1],"x"]
                z,h=acb(1.25),acb(2)**-30
                v=lambda t: quotient_value(args,{"x":t})
                slope=(v(z+h)-v(z-h))/(2*h)
                expected=analytic(p,{"x":z})/analytic(q,{"x":z})
                self.assertLess(abs(slope-expected),1e-14)
