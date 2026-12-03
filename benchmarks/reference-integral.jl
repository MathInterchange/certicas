# Run the numerical verifier from an exact local Git object. The result is
# independent of the symbolic receipt. The candidate is a restricted arithmetic
# expression emitted by the TS adapter, prevalidated before interpolation.
checkout, pin, caseid, answer, family, original, rule, operation = ARGS
src(f) = read(`git -C $checkout show $(pin * ":" * f)`, String)
Base.include_string(Main, src("lib/common.jl"), "common.jl")
Base.include_string(Main, src("lib/mapleish.jl"), "mapleish.jl")
Base.include_string(Main, src("lib/integration_check.jl"), "integration_check.jl")
# The printer permits only these operations, the bound variable and the pinned scalar parameters.
function allowed(e)
    e isa Integer && return true
    e isa Symbol && (e in FNAMES || e in (:pi,:im) || (operation=="solve_linear_ivp" && e===:t)) && return true
    e isa Expr && e.head === :if && length(e.args) == 3 && return all(allowed, e.args)
    e isa Expr && e.head === :call && e.args[1] in (:(==), :>, :+, :-, :*, :/, :^, :sin, :cos, :tan, :cot, :csc, :sec, :exp, :atan, :atanh, :asin, :acos, :asinh, :acosh, :log, :abs, :real, :candidate_dilog, :sqrt, :sinh, :cosh, :tanh, :coth, :sech, :csch, :Ei, :erf, :erfc, :erfi, :Hypergeometric2F1, :Hypergeometric1F2, :AlgebraicLogSum, :ComplexLogSum, :RealPoleLogSum, :AppellF1, :FresnelC, :FresnelS, :Si, :Ci, :Shi, :Chi) &&
        all(allowed, e.args[2:end])
end
include("affine-reference.jl")
@eval Mapleish.Fns function candidate_2f1(a,b,c,z)
    setprecision(256) do
        ComplexF64(Main.AffineReference.gauss_moment(Complex{BigFloat}.((a,b,c,z))...))
    end
end
include("component-reference.jl")
const arb_prefix = startswith(answer, "MomentExpression(") ? "MomentExpression(" : startswith(answer, "PolylogExpression(") ? "PolylogExpression(" : "PoleExpression("
const pole_candidate = startswith(answer, arb_prefix)
const wave_candidate = startswith(answer, "TaylorTransport(")
const component_candidate = startswith(answer,"ComponentExpression(")
const finite_affine = startswith(answer, "Which(")
pole_candidate || wave_candidate || component_candidate || finite_affine || allowed(Meta.parse(answer)) || error("Candidate outside the numerical adapter's grammar")
# Only the candidate evaluator expands these entire functions. Preserve its
# submitted spelling for the workload and leave the reference integrand alone.
# Evaluate candidate special functions at both real and complex stencil points.
# This helper has a separate name from every upstream reference function.
# Within the radius bound the high-precision Taylor terms decrease by at
# least a factor of two before the termination test (absolute tail < 2e-55).
@eval Mapleish.Fns function candidate_wave_integral(z, odd, hyperbolic)
    abs(z) <= 32 || error("outside the numerical series radius budget")
    setprecision(256) do
        w = Complex{BigFloat}(z)
        k = odd ? 1 : 2
        term = odd ? w : (hyperbolic ? w^2/2 : -w^2/2)
        total = odd ? zero(w) : BigFloat(Base.MathConstants.eulergamma) + log(w)
        for _ in 1:256
            total += term/k
            k > 48 && abs(term/k) < big"1e-55" && return ComplexF64(total)
            term *= (hyperbolic ? w^2 : -w^2)/((k+1)*(k+2))
            k += 2
        end
        error("numerical series did not converge within budget")
    end
end
# The pinned library supplies real Ei and complex E1. Use Ei's real value
# on the real axis, and its principal analytic continuation off the cut.
@eval Mapleish.Fns import SpecialFunctions: expint
@eval Mapleish.Fns candidate_ei(z) = isreal(z) ? expinti(real(z)) : -expint(-z) + im*pi*sign(imag(z))
Base.include(Mapleish.Fns, joinpath(@__DIR__, "dilog-reference.jl"))
Base.include(Mapleish.Fns, joinpath(@__DIR__, "appell-reference.jl"))
@eval Mapleish.Fns import LinearAlgebra: eigvals, diagm
# Evaluate the submitted logarithms at the roots of the submitted polynomial.
# The eigensolver serves only the workload's independent finite-difference grade.
@eval Mapleish.Fns function candidate_log_sum(project, split_real, x, n, coeffs...)
    (!project || isreal(x)) && n isa Integer && 2 <= n <= 8 && n+2 <= length(coeffs) <= n+18 || error("outside root-sum budget")
    p, w = collect(Float64, coeffs[1:n+1]), coeffs[n+2:end]
    companion = diagm(-1 => ones(n-1))
    companion[:,end] = p[1:end-1] ./ (-p[end])
    term(r) = split_real && isreal(r) ? log(complex(x-r)^2)/2 : log(complex(x-r))
    total = sum(evalpoly(r,w)*term(r) for r in eigvals(companion))
    return project ? real(total) : total
end
@eval Mapleish.Fns function candidate_1f2(a,b,c,z)
    abs(z)<=32 && abs(a)<=64 && real(b)>0 && real(c)>0 || error("outside the 1F2 series budget")
    setprecision(256) do
        A,B,C,Z=Complex{BigFloat}.((a,b,c,z))
        total=term=one(Z)
        for k in 0:255
            term *= Z*(A+k)/((B+k)*(C+k)*(k+1))
            total += term
            k>64 && abs(term)<big"1e-55" && return ComplexF64(total)
        end
        error("1F2 series did not converge within budget")
    end
end
function numerical_form(e)
    e isa Expr || return e
    # Julia prints an AST for -(-1) as --1, which its parser rejects.
    if e.head === :call && length(e.args) == 2 && first(e.args) === :- && last(e.args) isa Integer
        return -big(last(e.args))
    end
    # The pinned evaluator supplies complex scalars even for real parameters.
    # Conversion rejects a genuinely nonreal operand before ordering it.
    if e.head === :call && e.args[1] === :>
        lhs, rhs = numerical_form.(e.args[2:end])
        return :(Float64($lhs) > Float64($rhs))
    end
    if e.head === :call && e.args[1] in (:AlgebraicLogSum,:ComplexLogSum,:RealPoleLogSum)
        return Expr(:call,:candidate_log_sum,e.args[1]===:AlgebraicLogSum,e.args[1]===:RealPoleLogSum,numerical_form.(e.args[2:end])...)
    end
    if e.head === :call && e.args[1] === :Hypergeometric2F1
        return Expr(:call,:candidate_2f1,numerical_form.(e.args[2:end])...)
    end
    if e.head === :call && e.args[1] === :Hypergeometric1F2
        return Expr(:call,:candidate_1f2,numerical_form.(e.args[2:end])...)
    end
    if e.head === :call && e.args[1] === :AppellF1
        return Expr(:call, :candidate_appell_f1, numerical_form.(e.args[2:end])...)
    end
    if e.head === :call && e.args[1] in (:FresnelC, :FresnelS)
        z = numerical_form(only(e.args[2:end]))
        plus = :((1+im)/2 * erf((1-im)*sqrt(pi)*$z/2))
        minus = :((1-im)/2 * erf((1+im)*sqrt(pi)*$z/2))
        return e.args[1] === :FresnelC ? :(($plus+$minus)/2) : :(($plus-$minus)/(2*im))
    end
    if e.head === :call && e.args[1] === :Ei
        return Expr(:call, :candidate_ei, numerical_form(only(e.args[2:end])))
    end
    if e.head === :call && e.args[1] in (:Si, :Ci, :Shi, :Chi)
        name = e.args[1]
        return Expr(:call, :candidate_wave_integral, numerical_form(only(e.args[2:end])),
                    name in (:Si, :Shi), name in (:Shi, :Chi))
    end
    return Expr(e.head, numerical_form.(e.args)...)
end
const numeric_answer = !pole_candidate && !wave_candidate && occursin(r">|ComplexLogSum|RealPoleLogSum|AlgebraicLogSum|Hypergeometric[12]F[12]|AppellF1|Fresnel|\b(Ei|Si|Ci|Shi|Chi)\(", answer) ? string(numerical_form(Meta.parse(answer))) : answer
const sum_job = operation == "sum_polynomial_geometric"
const invariant_job = operation == "polynomial_invariant"
const names = invariant_job ? [:a,:b,:c,:x] : operation=="solve_linear_ivp" ? [:t] : sum_job ? (family=="E" && caseid=="27" ? Symbol[] : [:n]) : family in ("D","E") ? [:x] : FNAMES
function enclosure_evaluator(answer, pole)
    python = get(ENV, "WAVE_PYTHON", "python3")
    script = joinpath(@__DIR__, pole ? "laurent_poles.py" : "wave_transport.py")
    io = open(`$python -B $script`, "r+")
    # The candidate is the literal MathJSON program printed by reference.mjs.
    println(io, chop(answer;head=length(pole ? arb_prefix : "TaylorTransport("),tail=1))
    flush(io)
    atexit(() -> close(io))
    pt -> begin
        params = [string('"', k, "\":", k===:x ? string("[",Float64(real(v)),",",Float64(imag(v)),"]") : string(Float64(real(v)))) for (k,v) in pt]
        println(io, "{", join(params, ","), "}")
        flush(io)
        line = readline(io)
        startswith(line,"error ") && error(line)
        re,impart=parse.(Float64,split(line))
        complex(re,impart)
    end
end
const answer_at = (wave_candidate || pole_candidate) ? enclosure_evaluator(answer, pole_candidate) : component_candidate ? ComponentReference.evaluator(answer) : finite_affine ? affine_reference_evaluator(answer, names) : Mapleish.make_evaluator(numeric_answer, names)
EVAL(out, pt) = try answer_at(pt) catch; nothing end
if length(ARGS) == 10 && ARGS[9] == "--branch-probes"
    include("branch-probes.jl")
    branch_probes(original, answer_at, ARGS[10])
    exit()
end
verdict, note = if family == "F"
    row = only(filter(s -> startswith(s, caseid*"\t"), split(src("F_integration/sample.tsv"), '\n')))
    id, _, _, integrand, variable, _, reference = split(row, '\t')
    variable == "x" || error("Unsupported bound variable")
    integrand == original || error("F integrand mismatch")
    sample = analytic_complex_sample(integrand) ? FCOMPLEX_POINT : nothing
    check_integral(answer, String(integrand), String(reference); complex_point=sample)
elseif family == "H"
    # The pinned problem builder reads rules.tsv relative to its own source.
    mktempdir(first(DEPOT_PATH)) do dir
        write(joinpath(dir, "rules.tsv"), src("H_osr/rules.tsv"))
        Base.include_string(Main, src("H_osr/problems.jl"), joinpath(dir,"problems.jl"))
        Base.invokelatest() do
            job = PROBLEMS[parse(Int, caseid)]
            integrand, variable, _ = job.args(nothing)
            startswith(job.name, rule * " ") && integrand == original && variable == "x" ||
                error("H workload does not match its pinned index, rule and source")
            job.check(answer)
        end
    end
elseif family == "D"
    Base.include_string(Main, src("D_coverage/problems.jl"), "problems.jl")
    Base.invokelatest() do
        job = PROBLEMS[parse(Int, caseid)]
        job.name == original && job.op == (invariant_job ? Dict("15"=>:resultant,"16"=>:discriminant,"19"=>:det)[caseid] : operation=="solve_linear_ivp" ? :desolve_ivp : sum_job ? :sum : :integrate) || error("D request mismatch")
        (job.check(answer), job.name)
    end
elseif family == "E"
    mktempdir(first(DEPOT_PATH)) do dir
        # Only the original problem definitions and checkers are required here.
        # The submitted candidate has already been computed by the TS runner.
        global SYSTEM_KEY = "candidate"
        global OPS = Dict{Symbol,Any}()
        write(joinpath(dir, "tasks_candidate.jl"), "const TASKS = Dict()")
        write(joinpath(dir, "zero_reference.jl"), src("E_suite/zero_reference.jl"))
        Base.include_string(Main, src("E_suite/problems.jl"), joinpath(dir,"problems.jl"))
        Base.invokelatest() do
            job = PROBLEMS[parse(Int, caseid)]
            job.name == original && job.category == (sum_job ? "Sums and products" : "Indefinite integrals") || error("E request mismatch")
            (job.check(answer), job.name)
        end
    end
else
    error("Unknown integration family")
end
println(verdict)
println(note)
