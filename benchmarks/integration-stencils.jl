# Inspect the reference integrand alone at the pinned derivative stencils.
const include_parameters = !isempty(ARGS) && first(ARGS) == "--parameters"
include_parameters && popfirst!(ARGS)
isempty(ARGS) && error("Pass at least one F or H case, for example F100 H433")
all(id -> occursin(r"^[FH][1-9][0-9]*$", id), ARGS) || error("Expected F/H case IDs")
checkout = ENV["BENCHMARK_CHECKOUT"]
pin = strip(read(Cmd(`node --input-type=module -e "import {pin} from './workload.mjs'; console.log(pin)"`; dir=@__DIR__), String))
blob(file) = read(`git -C $checkout show $(pin * ":" * file)`, String)
for file in ("lib/common.jl", "lib/mapleish.jl", "lib/integration_check.jl")
    Base.include_string(Main, blob(file), basename(file))
end

function report(id, integrand, params, points, reference, complex_point)
    valid = Float64[]
    failures = String[]
    try
        names = Symbol[:x; sort!(collect(keys(params)); by=string)]
        ev = Mapleish.make_evaluator(integrand, names)
        for x in points
            try
                values = [ev(merge(params, Dict(:x=>t))) for t in (x, x-1e-5, x+1e-5)]
                if all(v -> isfinite(v) && abs(imag(v)) <= 1e-9 * max(abs(v), 1.0), values)
                    push!(valid, x)
                else
                    push!(failures, "nonreal or nonfinite")
                end
            catch err
                push!(failures, first(split(sprint(showerror, err), '\n')))
            end
        end
    catch err
        push!(failures, first(split(sprint(showerror, err), '\n')))
    end
    if occursin("Unintegrable", reference) || occursin("CannotIntegrate", reference)
        pushfirst!(failures, "reference marks no closed form")
    end
    fields = Any[id, length(valid), join(valid, ","), complex_point === nothing ? "none" : string(complex_point), join(unique(failures), " / ")]
    include_parameters && push!(fields, join((string(k, "=", params[k]) for k in sort!(collect(keys(params)); by=string)), ","))
    println(join(fields, "\t"))
end

println("case\treal_stencils\tabscissae\tcomplex_point\treference_notes", include_parameters ? "\tparameters" : "")
if any(startswith("F"), ARGS)
    rows = Dict(first(split(line, '\t')) => split(line, '\t') for line in
                split(chomp(blob("F_integration/sample.tsv")), '\n')[2:end])
    for id in filter(startswith("F"), ARGS)
        row = rows[id[2:end]]
        report(id, String(row[4]), FPARAMS, FPOINTS, row[7], analytic_complex_sample(row[4]) ? FCOMPLEX_POINT : nothing)
    end
end
if any(startswith("H"), ARGS)
    mktempdir(first(DEPOT_PATH)) do dir
        write(joinpath(dir, "rules.tsv"), blob("H_osr/rules.tsv"))
        Base.include_string(Main, blob("H_osr/problems.jl"), joinpath(dir, "problems.jl"))
        Base.invokelatest() do
            for id in filter(startswith("H"), ARGS)
                job = PROBLEMS[parse(Int, id[2:end])]
                integrand, _, params = job.args(nothing)
                report(id, integrand, params, job.real_points, "", job.complex_point)
            end
        end
    end
end
