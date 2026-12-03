# Read the sign of the imaginary zero produced by the pinned source evaluator.
checkout, pin = ARGS
Base.include_string(Main, read(`git -C $checkout show $(pin * ":lib/mapleish.jl")`, String), "mapleish.jl")

function report(case, expr, params)
    names = collect(keys(params))
    function value(e)
        fn = Core.eval(Mapleish.Fns, Expr(:->, Expr(:tuple, names...), e))
        Base.invokelatest(fn, (params[n] for n in names)...)
    end
    function scan(e)
        e isa Expr || return
        if e.head == :call && (e.args[1] === :sqrt ||
                e.args[1] === :^ && !isinteger(value(e.args[3])))
            z = value(e.args[2])
            if real(z) < 0 && iszero(imag(z))
                side = signbit(imag(z)) ? "lower" : "upper"
                println(join((case, real(params[:x]), e.args[2], z, side), '\t'))
            end
        end
        foreach(scan, e.args)
    end
    scan(expr)
end

println("case\treal coordinate\tbase of fractional power\tpinned base value\tside")
for line in eachline(stdin)
    case, source, assignments = split(line, '\t')
    params = Dict(Symbol(k) => ComplexF64(parse(Float64, v)) for (k,v) in
                  (split(pair, '=') for pair in split(assignments, ',')))
    for x in (0.31, 0.71)
        params[:x] = ComplexF64(x)
        report(case, Mapleish.julia_expr(source), params)
    end
end
