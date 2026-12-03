# Emit the executable workload inputs through the pinned adapter's own
# MathJSON translator. Conversion failures keep their original index and text.
checkout, pin = ARGS
src(path) = read(`git -C $checkout show $(pin * ":" * path)`, String)
Base.include_string(Main, src("lib/common.jl"), "common.jl")
Base.include_string(Main, src("lib/mapleish.jl"), "mapleish.jl")
Base.include_string(Main, src("lib/integration_check.jl"), "integration_check.jl")
Base.include_string(Main, src("lib/adapters/computeengine.jl"), "computeengine.jl")

include("extended-mathjson.jl")

function emit(family, index, expr, variable; rule=nothing, conditions=nothing, sampled=nothing)
    converted, failure = try
        (to_mathjson(String(expr)), nothing)
    catch err
        ("null", first(sprint(showerror, err), 180))
    end
    pinned_failure = failure
    if failure !== nothing
        try
            converted = extended_mathjson(Meta.parse(expr))
            failure = nothing
        catch err
            failure = first(sprint(showerror, err), 180)
        end
    end
    # No source field contains literal tabs or newlines in these TSV catalogs.
    fields = [jsonstr("family")*":"*jsonstr(family), "\"index\":"*string(index),
              "\"original\":"*jsonstr(expr), "\"variable\":"*jsonstr(variable),
              "\"source\":"*converted]
    rule === nothing || push!(fields, "\"rule\":"*jsonstr(rule))
    conditions === nothing || push!(fields, "\"sampleConditions\":"*jsonstr(conditions))
    sampled === nothing || push!(fields, "\"sampleParameters\":{" * join([jsonstr(k)*":"*string(v) for (k,v) in sort!(collect(sampled); by=x->string(first(x)))], ",") * "}")
    if pinned_failure !== nothing
        push!(fields, "\"pinnedConversionError\":"*jsonstr(replace(pinned_failure, r"\s+" => " ")))
        failure === nothing && push!(fields, "\"translator\":\"extended-mathjson/1\"")
    end
    failure === nothing || push!(fields, "\"conversionError\":"*jsonstr(replace(failure, r"\s+" => " ")))
    println("{", join(fields, ","), "}")
end

for line in split(chomp(src("F_integration/sample.tsv")), '\n')[2:end]
    fields = split(line, '\t')
    emit("F", parse(Int,fields[1]), fields[4], fields[5])
end
mktempdir(first(DEPOT_PATH)) do dir
    write(joinpath(dir, "rules.tsv"), src("H_osr/rules.tsv"))
    Base.include_string(Main, src("H_osr/problems.jl"), joinpath(dir,"problems.jl"))
    Base.invokelatest() do
        rules = Dict(r.id => r for r in RULES)
        for (i, job) in enumerate(PROBLEMS)
            expr, var, params = job.args(nothing)
            id = first(split(job.name, ' '))
            r = rules[id]
            sampled = Dict(k=>params[k] for k in r.variables if k != :x && haskey(params,k))
            emit("H", i, expr, var; rule=id, conditions=r.conditions, sampled)
        end
    end
end
