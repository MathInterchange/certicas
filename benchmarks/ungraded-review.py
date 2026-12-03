"""Stratified supplementary checks of archived kernel answers without a grade."""

import argparse
import csv
import json
import re
import sys
from pathlib import Path
from runpy import run_path
from collections import defaultdict
from fractions import Fraction

from flint import acb, arb, ctx, fmpq_poly
from primitive_tube import analytic
from derivative_diagnostic import derivative_diagnostic, diagnostic_jets

here = Path(__file__).resolve().parent
domain_check = run_path(str(here / "stencil-domains.py"))["check"]
ctx.prec = 256


def heads(expr):
    if isinstance(expr, list):
        yield expr[0]
        for arg in expr[1:]:
            yield from heads(arg)


def structure(row):
    if row["family"] in {"D", "J"}:
        return {"D": "periodic equation", "J": "univariate representation"}[
            row["family"]
        ]
    source = set(heads(row["input"]))
    result = set(heads(row["value"]))
    if "FormalDerivativeAt" in source:
        return "function jets"
    for label, operators in [
        ("function jets", {"FormalDerivativeAt"}),
        ("transport", {"TaylorTransport"}),
        ("elliptic", {"EllipticF", "EllipticE", "EllipticPi"}),
        ("hypergeometric", {"Hypergeometric2F1", "AppellF1", "BetaIncomplete"}),
        ("piecewise", {"Which", "Piecewise"}),
    ]:
        if result & operators:
            return label
    for label, operators in [
        (
            "inverse functions",
            {"Arctan", "Arcsin", "Arccos", "Artanh", "Arctanh", "Arcsinh", "Arccosh"},
        ),
        ("hyperbolic", {"Cosh", "Sinh", "Tanh", "Sech", "Coth", "Csch"}),
        ("circular", {"Sin", "Cos", "Tan", "Cot", "Sec", "Csc"}),
        ("exp or log", {"Ln", "Log", "Exp"}),
        ("powers and radicals", {"Power", "Sqrt", "Root"}),
    ]:
        if source & operators:
            return label
    return "other"


def equation_sample(row):
    value = row["value"]
    assert value[0] == "Union" and len(value) == 3
    for branch in value[1:]:
        assert branch[0] == "ImageSet" and branch[2] == "Integers"
        f, expr, param = branch[1]
        assert f == "Function"

        # Evaluate the coefficient of pi exactly at distant integer periods.
        def linear(e, k):
            if isinstance(e, int):
                return Fraction(e), 0
            if e == param:
                return Fraction(k), 0
            if e == "Pi":
                return 0, Fraction(1)
            (a, b), (c, d) = [linear(v, k) for v in e[1:]]
            if e[0] == "Add":
                return a + c, b + d
            if e[0] == "Multiply" and b * d == 0:
                return a * c, a * d + b * c
            if e[0] == "Divide" and c and d == 0:
                return a / c, b / c
            raise ValueError(e)

        for k in (-19, 37):
            a, b = linear(expr, k)
            assert a == 0 and b % 2 in (Fraction(1, 3), Fraction(5, 3))
    return ["k=-19,37 (both families)", "exact residues agree"]


def rur_sample(row):
    v = row["value"]
    cubic = fmpq_poly([10, -11, 0, 40])
    s = fmpq_poly([0, 1])
    t = sum(v["linear_form"][:-1]) * s

    def at(coeff):
        acc = fmpq_poly()
        for a in reversed(coeff):
            acc = (acc * t + int(a)) % cubic
        return acc

    den = at(v["denom"])
    assert at(v["elim"]) == 0 and den.gcd(cubic).degree() == 0
    assert len(v["param"]) == 5 and all(at(p) == (s * den) % cubic for p in v["param"])
    return ["all 3 roots on diagonal", "exact eliminant and 5 coordinates agree"]


def principal_axis(expr, env):
    """Specialize fractional powers on an interval entirely on the negative real ray."""
    if not isinstance(expr, list):
        return expr
    op, *args = expr
    if op in ("Function", "Sum", "Product", "Integrate", "TaylorTransport"):
        return expr
    args = [principal_axis(arg, env) for arg in args]
    expr = [op, *args]
    if op not in ("Power", "Sqrt"):
        return expr
    exponent = args[1] if op == "Power" else ["Divide", 1, 2]
    if isinstance(exponent, int):
        return expr
    try:
        base = analytic(args[0], env)
    except (ValueError, TypeError, KeyError, AttributeError, IndexError):
        return expr
    if not base.imag.is_zero() or not base.real < 0:
        return expr
    phase = (
        "ImaginaryUnit"
        if exponent == ["Divide", 1, 2]
        else ["Exp", ["Multiply", "ImaginaryUnit", "Pi", exponent]]
    )
    return ["Multiply", phase, ["Power", ["Negate", args[0]], exponent]]


def derivative_sample(row, case, point, stencil, exhaustive=False):
    anchor = float(re.search(r"`([\d.eE+-]+)`", point)[1])
    params = dict(p.split("=") for p in stencil["parameters"].split(",") if p)
    pinned = params.copy()
    params.update(re.findall(r"`(\w+)=([\d.eE+-]+)`", point))
    if case in {"F607", "F609"}:
        params["m"] = "2"
        context = row["trace"]["context"]
        remaining = []
        for premise in context["premises"]:
            expr = json.loads(premise["expression"]["source"]["text"])
            if expr[0] == "RealDifferentiableThroughOrder":
                assert (
                    expr[1] in (["f", "x"], ["g", "x"])
                    and expr[2] == "x"
                    and expr[3] in (1, ["Add", 1, "m"])
                )
            else:
                remaining.append(premise)
        row = {
            **row,
            "input": diagnostic_jets(row["input"]),
            "value": diagnostic_jets(row["value"]),
            "trace": {**row["trace"], "context": {**context, "premises": remaining}},
        }
    local = {**stencil, "parameters": ",".join(k + "=" + v for k, v in params.items())}
    points = []
    outcomes = []
    for x in dict.fromkeys(
        [
            -anchor - 1 / 32,
            anchor + 1 / 32,
            anchor - 1 / 32,
            anchor + 1 / 128,
            anchor - 1 / 128,
        ]
    ):
        box = acb(arb(x, arb(2) ** -19))
        if domain_check(row, local, [("supplement", box)]) != "covered":
            continue
        outcome = derivative_diagnostic(
            row, x, params, step_bits=25, relative_only=True, keep_enclosure=True
        )
        if outcome == "Inconclusive":
            # A common integration constant with a finite enclosure can dominate
            # two nearby values. A wider step trades cancellation for truncation.
            with ctx.workprec(512):
                retry = derivative_diagnostic(
                    row,
                    x,
                    params,
                    step_bits=20,
                    relative_only=True,
                    keep_enclosure=True,
                )
            outcome += " at 2^-25 then " + retry + " at 2^-20"
        if (
            exhaustive
            and "Inconclusive" in outcome
            and not "Agrees" in outcome
            and params.get("a") == "0"
            and pinned.get("a") != "0"
        ):
            ordinary = {**params, "a": pinned["a"]}
            local_ordinary = {
                **stencil,
                "parameters": ",".join(k + "=" + v for k, v in ordinary.items()),
            }
            if domain_check(row, local_ordinary, [("supplement", box)]) == "covered":
                retry = derivative_diagnostic(
                    row,
                    x,
                    ordinary,
                    step_bits=25,
                    relative_only=True,
                    keep_enclosure=True,
                )
                outcome += " then " + retry + " at a=" + pinned["a"]
        if exhaustive and outcome == "Evaluator unavailable":
            env = {k: acb(float(v)) for k, v in params.items()} | {"x": box}
            sample = {
                **row,
                **{k: principal_axis(row[k], env) for k in ("input", "value")},
            }
            if sample["input"] != row["input"] or sample["value"] != row["value"]:
                retry = derivative_diagnostic(
                    sample,
                    x,
                    params,
                    step_bits=25,
                    relative_only=True,
                    keep_enclosure=True,
                )
                outcome += " then " + retry + " on the principal real axis"
        points.append(str(x))
        outcomes.append(outcome)
        if len(points) == 2:
            break
    return [",".join(points) or "none", ",".join(outcomes) or "no covered stencil"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--all",
        action="store_true",
        help="check the entire cohort, starting with Taylor transport",
    )
    args = parser.parse_args()
    grouped = defaultdict(list)
    for line in (here / "results/comparison.jsonl").open():
        row = json.loads(line)
        if (
            row["mode"] != "kernel"
            or row.get("trace", {}).get("summary", {}).get("status") != "valid"
        ):
            continue
        if row["benchmarkVerdict"] == "unverified" or (
            row["benchmarkVerdict"] == "unsolved"
            and row.get("benchmarkEvidence", {})
            .get("note", "")
            .startswith("reference has no closed form;")
        ):
            grouped[structure(row)].append(row)
    section = (
        (here / "README.md")
        .read_text()
        .split("## Suggested diagnostic points for unverified results")[1]
        .split("<!-- end unverified probes -->")[0]
    )
    points = {
        line.split("|")[1].strip(): line.split("|")[-3].strip()
        for line in section.splitlines()
        if re.match(r"^\| [DFHJ]\d+ ", line)
    }
    with (here / "results/integration-stencils.tsv").open() as f:
        stencils = {r["case"]: r for r in csv.DictReader(f, delimiter="\t")}
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        ["case", "stratum", "cohort_size", "points", "supplementary_result"]
    )
    for label, group in sorted(
        grouped.items(), key=lambda item: (args.all and item[0] != "transport", item[0])
    ):
        group.sort(key=lambda r: (len(json.dumps(r["value"])), r["family"], r["index"]))
        selected = {0, len(group) // 2, len(group) - 1}
        for j, r in enumerate(group):
            case = r["family"] + str(r["index"])
            if (
                not args.all
                and j not in selected
                and case not in {"F67", "F362", "F607", "F609"}
            ):
                continue
            if case == "D2":
                result = equation_sample(r)
            elif case == "J4":
                result = rur_sample(r)
            else:
                result = derivative_sample(
                    r, case, points[case], stencils[case], args.all
                )
            writer.writerow([case, label, len(group), *result])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
