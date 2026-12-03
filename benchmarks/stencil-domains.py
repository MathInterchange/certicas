"""Discharge trace domains on the pinned numerical stencils with Arb ball arithmetic."""

import csv
import json
from primitive_tube import (
    cover_tube,
    cover_log_derivative_tube,
    cover_segment,
    cover_additive_log_segment,
    cover_square_root_quotient,
    literal_rational,
)
from wave_transport import WaveChart, compile_expr
from pathlib import Path
from flint import acb, arb, ctx

ctx.prec = 160
RESULTS = Path(__file__).parent / "results"


def evaluate(expr, env):
    if isinstance(expr, int):
        return acb(expr)
    if isinstance(expr, str):
        if expr == "ImaginaryUnit":
            return acb(0, 1)
        return acb(arb.pi()) if expr == "Pi" else env[expr]
    op, *args = expr
    xs = [evaluate(a, env) for a in args]
    a = xs[0]
    if op in ("Add", "Subtract", "Multiply", "Divide", "Power"):
        b = xs[1]
        if op == "Add":
            return a + b
        if op == "Subtract":
            return a - b
        if op == "Multiply":
            return a * b
        if op == "Divide":
            return a / b
        if b.imag.is_zero() and b.real.is_integer():
            return a ** int(b.real.unique_fmpz())
        return a**b
    if op == "Negate":
        return -a
    if op == "Re":
        return acb(a.real)
    if op == "Floor" and a.imag.is_zero() and a.real.floor().is_exact():
        return acb(a.real.floor())
    if op == "Im":
        return acb(a.imag)
    if op == "Abs":
        return acb(abs(a))
    if op in (
        "Sec",
        "Csc",
        "Cot",
        "Sech",
        "Csch",
        "Coth",
        "Arcsin",
        "Arccos",
        "Arctan",
        "Arcsinh",
        "Arccosh",
        "Arcsec",
        "Arccsc",
        "Arccot",
        "Arcsech",
        "Arccsch",
        "Arccoth",
        "Arctanh",
    ):
        return compile_expr([op, "x"], {})(a)
    fn = {
        "Sin": "sin",
        "Cos": "cos",
        "Tan": "tan",
        "Sqrt": "sqrt",
        "Ln": "log",
        "LambertW": "lambertw",
        "Exp": "exp",
        "Sinh": "sinh",
        "Cosh": "cosh",
        "Tanh": "tanh",
    }.get(op)
    if fn:
        return getattr(a, fn)()
    raise ValueError(op)


def discharged(expr, env):
    """False includes undecidable comparisons and unimplemented predicates."""
    op, *args = expr
    if op == "Not" and args[0][0] == "Element" and args[0][2] == "Integers":
        try:
            a = evaluate(args[0][1], env)
            return a.is_finite() and a.imag.is_zero() and not a.real.contains_integer()
        except (ValueError, KeyError, ZeroDivisionError):
            return False
    if op == "And":
        return all(discharged(a, env) for a in args)
    if op == "Or":
        return any(discharged(a, env) for a in args)
    try:
        a = evaluate(args[0], env)
        if not a.is_finite():
            return False
        if op == "Element":
            return belongs(a, {"Integers": "Z", "Reals": "R"}.get(args[1]))
        b = evaluate(args[1], env)
        if not b.is_finite():
            return False
        if op == "Equal":
            return (a - b).is_zero()
        if op == "NotEqual":
            return not (a - b).contains(0)
        if not (a.imag.is_zero() and b.imag.is_zero()):
            return False
        x, y = a.real, b.real
        return {
            "Greater": x > y,
            "GreaterEqual": x >= y,
            "Less": x < y,
            "LessEqual": x <= y,
        }.get(op, False)
    except (ValueError, KeyError, TypeError, IndexError, ZeroDivisionError):
        return False


def belongs(value, domain):
    if domain == "C":
        return value.is_finite()
    if not value.imag.is_zero():
        return False
    return domain == "R" or (domain == "Z" and value.real.is_integer())


def boxes(stencil):
    # 0.000011 encloses h=1e-5, including the Float64 endpoint rounding.
    radius = arb("0.000011")
    for x in filter(None, stencil["abscissae"].split(",")):
        yield x, acb(arb(float(x), radius))
    if stencil["complex_point"] != "none":
        z = complex(stencil["complex_point"].replace(" ", "").replace("im", "j"))
        yield str(z), acb(arb(z.real, radius), arb(z.imag, radius))


def check(row, stencil, diagnostic_boxes=None, witnesses=None):
    context = row["trace"]["context"]
    params = {
        name: float(value)
        for name, value in (
            pair.split("=") for pair in stencil["parameters"].split(",") if pair
        )
    }
    env = {k: acb(v) for k, v in params.items()}
    if diagnostic_boxes is None and int(stencil["real_stencils"]) < 4:
        return "fewer than four usable real stencils"
    charts = {}

    def obstruction(expr, premise_id):
        missing = f"unresolved premise {premise_id}"
        if expr[0] == "And":
            for term in expr[1:]:
                reason = obstruction(term, premise_id)
                if reason is not None:
                    return reason
            return None
        if expr[0] == "Or":
            return (
                None
                if any(obstruction(term, premise_id) is None for term in expr[1:])
                else missing
            )
        at = env["x"]
        try:
            if expr[0] == "RegularQuotientSegments" and len(expr) == 5:
                from quotient_series import quotient_value
                quotient_value(expr[1:], env, domain_only=True)
                return None
            if expr[0] == "HolomorphicExpression" and len(expr) == 3 and expr[2] == "x":
                from primitive_tube import analytic
                return None if analytic(expr[1], env).is_finite() else missing
            if expr[0] == "EulerPolynomialChart":
                from log_euler_parameters import right_half_plane

                _, block, start, end = expr
                if block[0] != "List" or len(block) < 2:
                    return "invalid Euler polynomial"
                return (
                    None
                    if right_half_plane(
                        [evaluate(v, env) for v in block[1:]],
                        evaluate(start, env),
                        evaluate(end, env),
                    )
                    else missing
                )
            if expr[0] in (
                "PrincipalPrimitivePath",
                "AdditiveLogPrimitivePath",
                "SquareRootQuotientPath",
            ):
                _, f, candidate, guards, variable, offsets = expr
                if variable != "x" or guards[0] != "List" or offsets[0] != "List":
                    return "invalid path chart"
                first = None
                for shift in offsets[1:]:
                    n, d = literal_rational(shift)
                    anchor = acb(at.real + arb(n) / d)
                    env["x"] = anchor
                    try:
                        reason = next(
                            (
                                r
                                for guard in guards[1:]
                                if (r := obstruction(guard, premise_id)) is not None
                            ),
                            None,
                        )
                    finally:
                        env["x"] = at
                    if reason is None:
                        try:
                            try:
                                cover_segment(f, candidate, anchor, at, env)
                            except ValueError:
                                if expr[0] == "SquareRootQuotientPath":
                                    cover_square_root_quotient(
                                        f, candidate, anchor, at, env
                                    )
                                    method = "locallyConstantSquareRootQuotient"
                                elif expr[0] == "AdditiveLogPrimitivePath":
                                    cover_additive_log_segment(
                                        f, candidate, anchor, at, env
                                    )
                                    method = "additiveLogDerivative"
                                else:
                                    raise
                                if witnesses is not None:
                                    witnesses.append({"stencil": label, method: True})
                            if n and witnesses is not None:
                                witnesses.append(
                                    {"stencil": label, "realAnchorOffset": [n, d]}
                                )
                            return None
                        except (
                            ValueError,
                            KeyError,
                            TypeError,
                            ZeroDivisionError,
                        ) as err:
                            reason = str(err)
                    if first is None:
                        first = reason
                return first or "no certified continuation path"
            if expr[0] in ("PrincipalPrimitiveTube", "LogDerivativeTube"):
                _, f, candidate, guards, variable = expr[:5]
                if variable != "x" or guards[0] != "List":
                    return "invalid tube definition"
                env["x"] = acb(at.real)
                try:
                    for guard in guards[1:]:
                        reason = obstruction(guard, premise_id)
                        if reason is not None:
                            return "real component guard: " + reason
                finally:
                    env["x"] = at
                if not at.imag.is_zero():
                    if expr[0] == "LogDerivativeTube":
                        cover_log_derivative_tube(f, candidate, expr[5], at, env)
                    else:
                        cover_tube(f, candidate, at, env)
                return None
            if (
                expr[0] == "Apply"
                and expr[1][0] == "Function"
                and expr[1][2] == "x"
                and expr[1][1][0] in ("RegularWaveChart", "ComponentWaveChart")
            ):
                at = compile_expr(expr[2], params)(at)
                if not at.is_finite():
                    return "inverse angle not enclosed"
                expr = expr[1][1]
            if expr[0] in ("RegularWaveChart", "ComponentWaveChart"):
                key = json.dumps(expr)
                if key not in charts:
                    regular = WaveChart(*expr[1:4], params)
                    source = (
                        WaveChart(expr[1], expr[4], ["List"], params)
                        if expr[0] == "ComponentWaveChart"
                        else None
                    )
                    charts[key] = regular, source
                regular, source = charts[key]
                if source is not None:
                    source.anchor(at.real)
                if source is None or not at.imag.is_zero():
                    regular.covers(at)
                return None
        except (ValueError, TypeError, KeyError, ZeroDivisionError) as err:
            return str(err)
        return None if discharged(expr, env) else missing

    for label, x in boxes(stencil) if diagnostic_boxes is None else diagnostic_boxes:
        env["x"] = x
        for var in context["variables"]:
            name = var["name"]
            domain = var["membership"]["arguments"][1]["name"]
            if name not in env or not belongs(env[name], domain):
                return f"{label} outside or missing declaration for {name} in {domain}"
        for premise in context["premises"]:
            expr = json.loads(premise["expression"]["source"]["text"])
            reason = obstruction(expr, premise["id"])
            if reason is not None:
                return f"{label} {reason}"
    return "covered"


def main():
    with (RESULTS / "integration-stencils.tsv").open() as f:
        stencils = {r["case"]: r for r in csv.DictReader(f, delimiter="\t")}
    with (RESULTS / "primitive-continuations.jsonl").open() as f:
        continuations = {
            r["binding"]: r["trace"] for line in f if (r := json.loads(line))
        }
    receipts = []
    for line in (RESULTS / "comparison.jsonl").read_text().splitlines():
        row = json.loads(line)
        if (
            row["family"] not in ("F", "H")
            or row.get("trace", {}).get("summary", {}).get("status") != "valid"
        ):
            continue
        if row.get("benchmarkVerdict") not in ("verified", "verified_numeric"):
            continue
        case = row["family"] + str(row["index"])
        steps = row["trace"]["steps"]
        binding = steps[-1]["assessment"]["evidence"]["binding"]
        status = (
            check(row, stencils[case])
            if len(steps) == 1
            else "multi-step scope unaudited"
        )
        continuation = continuations.get(binding)
        extension = {}
        if status != "covered" and continuation is not None:
            stencil = stencils[case]
            extended = "fewer than four usable real stencils"
            if int(stencil["real_stencils"]) >= 4 and len(steps) == 1:
                extended = "covered"
                paths = []
                for label, box in boxes(stencil):
                    claim = row if box.imag.is_zero() else {"trace": continuation}
                    extended = check(claim, stencil, [(label, box)], paths)
                    if extended != "covered":
                        break
            if extended == "covered":
                extension["continuationBinding"] = continuation["steps"][0][
                    "assessment"
                ]["evidence"]["binding"]
                if paths:
                    extension["paths"] = paths
                status = extended
            else:
                extension["continuationObstruction"] = extended
        receipts.append(
            dict(
                pin=row["pin"],
                case=case,
                mode=row["mode"],
                binding=binding,
                scope=status,
                **extension,
            )
        )
    (RESULTS / "stencil-domains.jsonl").write_text(
        "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in receipts)
    )


if __name__ == "__main__":
    main()
