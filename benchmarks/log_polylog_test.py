import json
from pathlib import Path
import subprocess
import unittest

from flint import acb, arb, ctx
from primitive_tube import analytic


class LogMoments(unittest.TestCase):
    def test_derivative_of_actual_emitted_moments(self):
        ctx.prec = 192
        script = """
import {logPolylogMoments} from "./cas/log-polylog-moments.ts";
const v=["Multiply","c",["Power","x","n"]];
const w=["Ln",["Multiply","d",["Power","x","m"]]];
for(const atom of [["Arctan",v],["Arctanh",v],["Ln",["Add",2,v]]]){
 const f=["Divide",["Multiply",w,atom],"x"];
 console.log(JSON.stringify([f,logPolylogMoments(f,["c","d","m","n"]).value()]));
}
"""
        data = subprocess.check_output(
            ["node", "--input-type=module", "-e", script],
            cwd=Path(__file__).resolve().parents[1],
            text=True,
        )
        h = arb(2) ** -35
        for line in data.splitlines():
            source, candidate = json.loads(line)
            for x in [acb("0.5"), acb("0.5", "0.125")]:
                for n in [0, 2]:
                    env = {"c": acb("0.25"), "d": acb(2), "m": acb(3), "n": acb(n)}
                    values = [analytic(candidate, {**env, "x": x + e}) for e in [-h, h]]
                    derivative = (values[1] - values[0]) / (2 * h)
                    self.assertLess(
                        abs(derivative - analytic(source, {**env, "x": x})).abs_upper(),
                        arb("1e-17"),
                    )
