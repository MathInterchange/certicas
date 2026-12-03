# Supplementary diagnostics on the literal submitted formula, independent of
# the pinned grader. Agreement is numerical evidence only.
function branch_probes(source, candidate, parameter_text)
    params = Dict(Symbol(k) => parse(Float64, v) for (k,v) in
                  (split(pair, '=') for pair in split(parameter_text, ',')))
    original = Mapleish.make_evaluator(source, FNAMES)
    at(fn, z) = Base.invokelatest(fn, merge(params, Dict(:x => z)))
    for x in (0.31, 0.71), y in (0.0, 0.0625, -0.0625)
        z = complex(x,y)
        for direction in (iszero(y) ? (1,) : (1, im))
            label = direction == 1 ? "horizontal" : "vertical"
            try
                expected = at(original,z)
                diff(h) = (at(candidate,z+h) - at(candidate,z-h))/(2h)
                a, b = diff(direction*1e-5), diff(direction*5e-6)
                tol = 2e-6 * max(abs(expected),abs(a),abs(b),1e-12) + 2e-9
                status = !all(isfinite, (expected,a,b)) ? "nonfinite" :
                         abs(a-b) > tol ? "unstable" :
                         abs(expected-b) > tol ? "mismatch" : "agrees"
                println(join((x,y,label,status,expected,a,b), '\t'))
            catch err
                println(join((x,y,label,"unavailable",nameof(typeof(err))), '\t'))
            end
        end
    end
end
