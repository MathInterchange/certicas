module ComponentReference

# FD(1;b;2;z) in its Euler parameter convention. Midpoint tanh-sinh
# quadrature is only the numerical evaluation of the emitted special function.
function eulerfd(b,z)
    previous=nothing
    for level in 2:8
        h=big(1)/2^level
        total=zero(Complex{BigFloat})
        for j in -5*2^level:5*2^level
            t=j*h
            w=big(pi)*sinh(t)
            v=exp(-abs(w))
            small=v/(1+v)
            u=w<0 ? small : 1-small
            complement=w<0 ? 1-small : small
            factor=prod((w<0 ? 1-z[k]*u : (1-z[k])+z[k]*complement)^(-b[k]) for k in eachindex(b))
            total+=factor*big(pi)*cosh(t)*small*(1-small)
        end
        total*=h
        previous!==nothing && abs(previous-total)<big"1e-27"*(1+abs(total)) && return total
        previous=total
    end
    error("Euler FD convergence budget exhausted")
end

# Preserve exact exponents supplied as rationals. A binary float also has an
# exact rational representation; it cannot establish an odd-denominator order.
function scalar(v)
    isreal(v) && return Rational{BigInt}(real(v))
    Complex{BigFloat}(v)
end
function component_power(a, b)
    if isreal(b) && isinteger(real(b)) && abs(real(b)) <= 10000
        return a^Int(real(b))
    end
    if isreal(a) && real(a)<0 && b isa Rational && isodd(denominator(b))
        magnitude=abs(BigFloat(real(a)))^BigFloat(b)
        return isodd(numerator(b)) ? -magnitude : magnitude
    end
    return Complex{BigFloat}(a)^Complex{BigFloat}(b)
end
function interpret(v,env)
    v isa Integer && return big(v)//1
    if v isa Symbol
        v===:True && return true
        haskey(env,v) || error("Unbound component symbol")
        return env[v]
    end
    v isa Expr && v.head===:call || error("Invalid component expression")
    op,args=v.args[1],v.args[2:end]
    ev(x)=interpret(x,env)
    op===:Which && return ev(args[1]) ? ev(args[2]) : ev(args[4])
    op===:And && return all(ev,args)
    op===:Or && return any(ev,args)
    op===:Function && return (xs...)->begin
        length(xs)==length(args)-1 || error("Function arity")
        interpret(args[1],merge(env,Dict(zip(args[2:end],xs))))
    end
    op===:Apply && return ev(args[1])((ev(arg) for arg in args[2:end])...)
    if op in (:Element,:RealDefined)
        op===:Element && args[2]!==:Reals && error("Unknown set")
        # For a real source require each intermediate power to be real.
        function defined(e)
            e isa Expr && !all(defined,e.args[2:end]) && return false
            a=ev(e)
            isfinite(a) && isreal(a)
        end
        return try defined(args[1]) catch; false end
    end
    xs=Any[ev(arg) for arg in args]
    op===:List && return xs
    op===:LauricellaFD && return xs[1]==1 && xs[3]==2 ? eulerfd(xs[2],xs[4]) : error("Unsupported FD indices")
    op===:Re && return real(only(xs))
    op===:Im && return imag(only(xs))
    op===:Abs && return abs(only(xs))
    op===:Negate && return -only(xs)
    a,b=xs
    op===:Equal && return a==b
    op===:NotEqual && return a!=b
    op===:Add && return a+b
    op===:Subtract && return a-b
    op===:Multiply && return a*b
    op===:Divide && return a/b
    op===:Power && return component_power(a, b)
    isreal(a) && isreal(b) || error("Nonreal comparison")
    op===:Min && return min(real(a),real(b))
    op===:Max && return max(real(a),real(b))
    op===:Greater && return real(a)>real(b)
    op===:Less && return real(a)<real(b)
    op===:GreaterEqual && return real(a)>=real(b)
    error("Unsupported component operator")
end
function evaluator(text)
    e=Meta.parse(text)
    e isa Expr && e.head===:call && e.args[1]===:ComponentExpression && length(e.args)==2 || error("Invalid candidate")
    pt->setprecision(192) do
        ComplexF64(interpret(e.args[2],Dict{Symbol,Any}(k=>scalar(v) for (k,v) in pt)))
    end
end
end
