# Candidate-only interpreter for piecewise candidates with finite sums. Parsed operator names
# are dispatched below; none of the submitted expression is evaluated as code.
module AffineReference
using SpecialFunctions: expinti, expint, gamma

const binary = (:Add,:Subtract,:Multiply,:Divide,:Power,:Equal,:GreaterEqual,:Binomial)
const inverse_wave = (:Arcsin,:Arccos,:Arcsinh,:Arccosh)
const unary = (inverse_wave...,:Tanh,:Coth,:Tan,:Cot,:Sin,:Cos,:Sinh,:Cosh,:Sqrt,:Re,:Negate,:Ln,:Abs,:Exp,:Factorial,:ExpIntegralEi)
const limit = 256
struct Unavailable <: Exception end
unavailable() = throw(Unavailable())

function validate(e, names, bound, depth, nodes)
    nodes[] += 1
    (depth > 160 || nodes[] > 32768) && return false
    e isa Integer && !(e isa Bool) && return abs(big(e)) <= 2^53-1
    e isa Symbol && return e === :ImaginaryUnit || e in names || e in bound
    e isa Expr && e.head === :call || return false
    op,args = e.args[1],e.args[2:end]
    child(x) = validate(x,names,bound,depth+1,nodes)
    op in unary && return length(args)==1 && child(args[1])
    op === :Hypergeometric2F1 && return length(args)==4 && all(child,args)
    op === :Hypergeometric1F1 && return length(args)==3 && all(child,args)
    op in binary && return length(args)==2 && all(child,args)
    op === :Integrate && return length(args)==2 && args[2]===:x && child(args[1])
    op === :Element && return length(args)==2 && args[2]===:Integers && child(args[1])
    op === :Which && return length(args)==4 && args[3]===:True &&
        args[1] isa Expr && args[1].head===:call && args[1].args[1] in (:Equal,:GreaterEqual,:Element) &&
        child(args[1]) && child(args[2]) && child(args[4])
    if op===:Sum && length(args)==2
        bounds=args[2]
        bounds isa Expr && bounds.head===:call && length(bounds.args)==4 && bounds.args[1]===:Limits || return false
        _,j,lo,hi=bounds.args
        j isa Symbol && occursin(r"^[A-Za-z][A-Za-z0-9_]*$",string(j)) && !(j in bound) || return false
        return child(lo) && (hi===:PositiveInfinity || child(hi)) && validate(args[1],names,union(bound,[j]),depth+1,nodes)
    end
    false
end

# Keep tests for zero, integrality and parameter order exact. A Float64
# parameter denotes the exact binary value actually passed by this verifier.
as_exact(z::Real) = Complex{Rational{BigInt}}(Rational{BigInt}(z))
as_exact(z::Complex) = Complex{Rational{BigInt}}(Rational{BigInt}(real(z)),Rational{BigInt}(imag(z)))
function small_integer(z)
    isreal(z) && isinteger(real(z)) && abs(real(z))<=limit || unavailable()
    Int(real(z))
end
function guard_size(z)
    for v in (real(z),imag(z))
        (ndigits(abs(numerator(v)),base=2)>8192 || ndigits(denominator(v),base=2)>8192) && unavailable()
    end
    z
end

# The candidate uses M(1,b,z). On this bounded stencil the successive
# term ratio is z/(b+j); once it stays below one half the tail is bounded.
function kummer_one(a,b,z)
    a == 1 && isreal(b) && abs(b) <= limit && abs(z) <= 64 || unavailable()
    isinteger(real(b)) && real(b)<=0 && unavailable()
    total = term = one(z)
    for j in 1:1024
        term *= z/(b+j-1)
        total += term
        real(b)+j > 2abs(z) && abs(term) < big"1e-55" && return total
    end
    unavailable()
end

# Taylor evaluation on the disk, using Pfaff's transformation when its
# argument is smaller. Outside the numerical budget the stencil is ungraded.
# Continue 2F1(1,d;d+1;z) along its nonreal straight ray from the
# origin. Taylor transport uses z G′ + d G = d/(1-z). Each disk avoids
# both singular points. The pinned grader still chooses all stencil points.
function gauss_transport(d,z)
    q=z/max(1,4abs(z))
    value=gauss_moment(1,d,d+1,q)
    for step in 1:512
        remaining=z-q
        iszero(remaining) && return value
        radius=min(abs(q),abs(1-q))/4
        last=abs(remaining)<=radius
        h=last ? remaining : remaining*(radius/abs(remaining))
        t=value; total=t; rhs=d/(1-q)
        for j in 0:2048
            t=(rhs-(j+d)*t)*h/((j+1)*q)
            total+=t
            rhs*=h/(1-q)
            # Subsequent homogeneous and forcing ratios are at most 1/2
            # and 1/4; bound their two absolute tails separately.
            if j>2abs(d)+2 && abs(t)+abs(rhs*h/q)<big"1e-60"
                break
            end
            j==2048 && unavailable()
        end
        last && return total
        q+=h; value=total
    end
    unavailable()
end
function gauss_moment(a,b,c,z)
    all(v->isreal(v) && abs(v)<=limit,(a,b,c)) || unavailable()
    isinteger(real(c)) && real(c)<=0 && unavailable()
    if z==1
        real(c-a-b)>0 && all(v->real(v)>0,(c,c-a,c-b)) || unavailable()
        return gamma(real(c))*gamma(real(c-a-b))/(gamma(real(c-a))*gamma(real(c-b)))
    end
    if c==b+1 && a==1 && !isreal(z) && min(abs(z),abs(z/(z-1)))>=1
        return gauss_transport(b,z)
    end
    scale=one(z)
    if abs(z/(z-1)) < abs(z)
        scale=(1-z)^(-real(a))
        b=c-b
        z=z/(z-1)
    end
    abs(z)<1 || unavailable()
    total=term=one(z)
    for j in 1:8192
        term*=z*(a+j-1)*(b+j-1)/(j*(c+j-1))
        total+=term
        # Bound all later term ratios using the size of the parameters.
        upper = j>abs(c) ? abs(z)*(1+abs(a)/j)*(1+abs(b)/j)/(1-abs(c)/j) : Inf
        # At the term cap, a certified absolute tail below 1e-32
        # suffices for the Float64 stencil adapter near z=1.
        tolerance = j==8192 ? big"1e-32" : big"1e-60"
        if upper<1 && abs(term)<(1-upper)*tolerance
            return scale*total
        end
    end
    unavailable()
end

# Evaluate only the submitted factorial moment, extracting its actual powers,
# multiplier and resonance branch. Other infinite sums have no evaluator here.
call(e,op,n)=e isa Expr && e.head===:call && length(e.args)==n+1 && e.args[1]===op
contains_index(e,j)=e==j || (e isa Expr && any(a->contains_index(a,j),e.args))
# Bound the submitted finite binomial sum at each Taylor order by
# (|L|+|Q|)^k/k!. The exponent k+l is the degree in the shifted coordinate.
function quadratic_wave_section(coefficient, inner, j, env, budget)
    call(coefficient,:Divide,2) && call(coefficient.args[3],:Factorial,1) || unavailable()
    k=coefficient.args[3].args[2]
    call(k,:Add,2) && k.args[2]==:(Multiply(2,$j)) && k.args[3] in (0,1) || unavailable()
    alternating=coefficient.args[2]
    call(alternating,:Power,2) && alternating.args[2] in (-1,1) && alternating.args[3]==j || unavailable()
    body,bounds=inner.args[2:3]
    call(bounds,:Limits,3) && bounds.args[3]==0 && bounds.args[4]==k || unavailable()
    l=bounds.args[2]
    l isa Symbol && l!=j && call(body,:Multiply,2) || unavailable()
    scaled,branch=body.args[2:3]
    call(scaled,:Multiply,2) && scaled.args[2]==:(Binomial($k,$l)) && call(scaled.args[3],:Multiply,2) || unavailable()
    function readpower(v,idx)
        call(v,:Which,4) && v.args[2]==:(Equal($idx,0)) && v.args[3]==1 && v.args[4]===:True || unavailable()
        p=v.args[5]
        call(p,:Power,2) && p.args[3]==idx || unavailable()
        (contains_index(p.args[2],j) || contains_index(p.args[2],l)) && unavailable()
        evaluate(p.args[2],env,budget)
    end
    linear=readpower(scaled.args[3].args[2],:(Subtract($k,$l)))
    quadratic=readpower(scaled.args[3].args[3],l)
    regular=call(branch,:Divide,2) && call(branch.args[2],:Hypergeometric2F1,4)
    if regular
        degree=:(Add(1,Add($k,$l)))
        gauss=branch.args[2]
        branch.args[3]==degree && gauss.args[2]==2 && gauss.args[3]==degree && gauss.args[4]==:(Add(1,$degree)) || unavailable()
        ray=gauss.args[5]
        call(ray,:Negate,1) && !contains_index(ray,j) && !contains_index(ray,l) || unavailable()
        ratio=evaluate(ray.args[2],env,budget)
        # Distance from zero to the complex segment 1+t*ratio.
        nearest=iszero(ratio) ? zero(real(ratio)) : clamp(-real(ratio)/abs2(ratio),0,1)
        separation=abs(1+nearest*ratio); separation>0 || unavailable()
        cache=Dict{Int,typeof(linear)}()
        M=0
    else
        call(branch,:Which,4) && call(branch.args[2],:Equal,2) && branch.args[2].args[3]==0 && branch.args[4]===:True || unavailable()
        d=branch.args[2].args[2]
        call(d,:Add,2) && call(d.args[2],:Add,2) && d.args[2].args[2]==1 && d.args[3]==:(Add($k,$l)) || unavailable()
        m=d.args[2].args[3]
        logterm=branch.args[3]
        any(e->contains_index(e,j)||contains_index(e,l),(m,logterm)) && unavailable()
        branch.args[5]==:(Divide(1,$d)) || unavailable()
        call(logterm,:Divide,2) && logterm.args[3]==2 && call(logterm.args[2],:Ln,1) &&
            call(logterm.args[2].args[2],:Power,2) && logterm.args[2].args[2].args[3]==2 || unavailable()
        M=evaluate(m,env,budget,true)
        isreal(M) || unavailable()
    end
    R=abs(linear)+abs(quadratic)
    R<=64 || unavailable()
    parity=k.args[3]; total=zero(linear); bound=regular ? inv(separation^2) : one(R)
    for n in 0:255
        if n%2==parity
            section=zero(total)
            for i in 0:n
                budget[]-=1; budget[]>=0 || unavailable()
                degree=1+real(M)+n+i
                factor=if regular
                    get!(cache,n+i+1) do
                        order=n+i+1
                        gauss_moment(2,order,order+1,-ratio)/order
                    end
                else
                    iszero(degree) ? evaluate(logterm,env,budget) : inv(BigFloat(degree))
                end
                section+=binomial(big(n),i)*linear^(n-i)*quadratic^i*factor
            end
            total+=alternating.args[2]^((n-parity)÷2)*section/factorial(big(n))
        end
        bound*=R/(n+1)
        if n+2+real(M)>=1 && R/(n+2)<=big"0.5" && 2bound<=big"1e-55"
            return total
        end
    end
    unavailable()
end
# Bound the integrated order-k term by exp(max(0,-Re((1+m)L))) *
# (|phase| exp(max(0,-Re(nL))))^k / k!. Evaluate the submitted Kummer
# parameters, never the source integrand or its benchmark reference.
function log_wave_section(branch,j,k,parity,sign,phase,env,budget)
    call(branch,:Divide,2) || unavailable()
    h,order=branch.args[2:3]
    call(order,:Add,2) && order.args[2]==k && order.args[3] isa Integer && 1<=order.args[3]<=9 || unavailable()
    call(h,:Hypergeometric1F1,3) && h.args[2]==1 && h.args[3]==:(Add($order,1)) || unavailable()
    exponent=h.args[4]
    call(exponent,:Negate,1) && call(exponent.args[2],:Multiply,2) || unavailable()
    degree,logterm=exponent.args[2].args[2:3]
    call(logterm,:Ln,1) && !contains_index(logterm,j) || unavailable()
    call(degree,:Add,2) && call(degree.args[2],:Add,2) && degree.args[2].args[2]==1 &&
        call(degree.args[3],:Multiply,2) && degree.args[3].args[3]==k || unavailable()
    m,n=degree.args[2].args[3],degree.args[3].args[2]
    (contains_index(m,j)||contains_index(n,j)) && unavailable()
    M=evaluate(m,env,budget,true); N=evaluate(n,env,budget,true)
    L=evaluate(logterm,env,budget); z=evaluate(phase,env,budget)
    stride=k===j ? 1 : 2
    R=abs(z)*exp(max(0,-real(N*L))); R<=64 || unavailable()
    bound=exp(max(0,-real((1+M)*L)))
    total=zero(z); raw=one(z)
    for i in 0:255
        if stride==1 || i%2==parity
            p=i+order.args[3]
            val=kummer_one(1,p+1,-(1+M+N*i)*L)
            total+=sign^((i-parity)÷stride)*raw*val/p
        end
        raw*=z/(i+1); bound*=R/(i+1)
        if R/(i+2)<=big"0.5" && 2bound<=big"1e-55"
            return total
        end
    end
    unavailable()
end
# Finite polynomial of logarithmic moments. Its integration-by-parts recurrence
# evaluates exactly the submitted inner sum without forming factorial ratios.
function endpoint_log_section(inner,j,k,parity,sign,phase,env,budget)
    term,bounds=inner.args[2:3]
    call(bounds,:Limits,3) && bounds.args[3]==0 || unavailable()
    h,degree=bounds.args[2],bounds.args[4]
    h isa Symbol && h!=j && call(degree,:Add,2) && degree.args[2]==k || unavailable()
    s=degree.args[3]; s isa Integer && 1<=s<=8 || unavailable()
    call(term,:Divide,2) && call(term.args[3],:Power,2) && term.args[3].args[3]==:(Add($h,1)) || unavailable()
    delta=term.args[3].args[2]
    call(delta,:Add,2) && call(delta.args[2],:Add,2) && delta.args[2].args[2]==1 &&
        call(delta.args[3],:Multiply,2) && delta.args[3].args[3]==k || unavailable()
    m,n=delta.args[2].args[3],delta.args[3].args[2]
    m isa Integer && m>=0 && n isa Integer && n>=1 || unavailable()
    top=term.args[2]
    call(top,:Multiply,2) && top.args[2]==:(Multiply(Power(-1,$h),Binomial($degree,$h))) &&
        call(top.args[3],:Multiply,2) && top.args[3].args[2]==:(Factorial($h)) || unavailable()
    mon=top.args[3].args[3]; idx=:(Subtract($degree,$h))
    call(mon,:Which,4) && mon.args[2]==:(Equal($idx,0)) && mon.args[3]==1 && mon.args[4]===:True &&
        call(mon.args[5],:Power,2) && mon.args[5].args[3]==idx || unavailable()
    logterm=mon.args[5].args[2]
    call(logterm,:Ln,1) && !contains_index(logterm,h) && !contains_index(logterm,j) || unavailable()
    L=evaluate(logterm,env,budget); z=evaluate(phase,env,budget)
    stride=k===j ? 1 : 2
    R=abs(z)*(abs(L)+inv(exp(big"1")*n))
    # Integral of v^m (|L|+|ln v|)^s; all quantities are positive.
    bound=sum(binomial(s,h)*abs(L)^(s-h)*factorial(h)/BigFloat(m+1)^(h+1) for h in 0:s)
    raw=one(z); total=zero(z)
    for i in 0:255
        if stride==1 || i%2==parity
            d=BigFloat(1+m+n*i); moment=inv(d); lp=one(L)
            for h in 1:(i+s)
                budget[]-=1; budget[]>=0 || unavailable()
                lp*=L; moment=(lp-h*moment)/d
            end
            total+=sign^((i-parity)÷stride)*raw*moment
        end
        raw*=z/(i+1); bound*=R/(i+1)
        if R/(i+2)<=big"0.5" && 2bound<=big"1e-55"
            return total
        end
    end
    unavailable()
end
function wave_section(body,j,env,budget)
    call(body,:Multiply,2) || unavailable()
    coefficient, branch=body.args[2:3]
    call(branch,:Sum,2) && call(coefficient,:Divide,2) && call(coefficient.args[2],:Power,2) && return quadratic_wave_section(coefficient,branch,j,env,budget)
    call(coefficient,:Divide,2) && call(coefficient.args[2],:Multiply,2) && call(coefficient.args[3],:Factorial,1) || unavailable()
    k=coefficient.args[3].args[2]
    (k===j || (call(k,:Add,2) && k.args[2]==:(Multiply(2,$j)) && k.args[3] in (0,1))) || unavailable()
    parity=k===j ? 0 : k.args[3]
    alternating, numerator=coefficient.args[2].args[2:3]
    call(alternating,:Power,2) && alternating.args[2] in (-1,1) && alternating.args[3]==j || unavailable()
    call(numerator,:Which,4) && numerator.args[2]==:(Equal($k,0)) && numerator.args[3]==1 && numerator.args[4]===:True || unavailable()
    pow=numerator.args[5]
    call(pow,:Power,2) && pow.args[3]==k && !contains_index(pow.args[2],j) || unavailable()
    call(branch,:Sum,2) && return endpoint_log_section(branch,j,k,parity,alternating.args[2],pow.args[2],env,budget)
    if call(branch,:Divide,2) && call(branch.args[2],:Hypergeometric1F1,3)
        return log_wave_section(branch,j,k,parity,alternating.args[2],pow.args[2],env,budget)
    end
    k===j && unavailable()
    call(branch,:Which,4) && call(branch.args[2],:Equal,2) && branch.args[2].args[3]==0 && branch.args[4]===:True || unavailable()
    d=branch.args[2].args[2]
    branch.args[3]==:(Divide(Ln(Power(x,2)),2)) && branch.args[5]==:(Divide(1,$d)) || unavailable()
    call(d,:Add,2) && call(d.args[2],:Add,2) && d.args[2].args[2]==1 && call(d.args[3],:Multiply,2) && d.args[3].args[3]==k || unavailable()
    m,n=d.args[2].args[3],d.args[3].args[2]
    (contains_index(m,j) || contains_index(n,j)) && unavailable()
    M,N=evaluate(m,env,budget,true),evaluate(n,env,budget,true)
    isreal(M) && isreal(N) || unavailable()
    delta=2real(N); degree=1+real(M)+parity*real(N)
    z=evaluate(pow.args[2],env,budget); abs(z)<=64 || unavailable()
    raw=parity==0 ? one(z) : z
    total=zero(z)
    for index in 0:1023
        budget[]-=1; budget[]>=0 || unavailable()
        order=2index+parity
        factor=iszero(degree) ? evaluate(branch.args[3],env,budget) : inv(BigFloat(degree))
        total+=raw*factor
        ratio=alternating.args[2]*z^2/((order+1)*(order+2))
        raw*=ratio
        degree+=delta
        # The next and all subsequent inverse degrees have no larger modulus
        # after the final resonance. For a constant zero degree use its log.
        if abs(ratio)<=big"0.5" && (iszero(delta) || degree*delta>0)
            bound=iszero(degree) ? abs(factor) : inv(abs(BigFloat(degree)))
            2abs(raw)*bound<=big"1e-55" && return total
        end
    end
    unavailable()
end

function evaluate(e, env, budget, exact=false)
    budget[] -= 1
    budget[] >= 0 || unavailable()
    if e isa Integer || e isa Symbol
        v=e === :ImaginaryUnit ? im : e isa Symbol ? env[e] : e
        return exact ? as_exact(v) : Complex{BigFloat}(v)
    end
    op=e.args[1]; a=e.args[2]
    arg(v)=evaluate(v,env,budget,exact)
    test(v)=evaluate(v,env,budget,true)
    op===:Which && return arg(test(a) ? e.args[3] : e.args[5])
    # No numerical integration of a still-open branch.
    op===:Integrate && unavailable()
    op===:Element && return (z=test(a); isreal(z) && isinteger(real(z)))
    if op===:Sum
        _,j,l,h=e.args[3].args
        if h===:PositiveInfinity
            !exact && l==0 || unavailable()
            return wave_section(a,j,env,budget)
        end
        lo,hi=small_integer(test(l)),small_integer(test(h))
        hi-lo<limit || unavailable()
        total=exact ? as_exact(0) : Complex{BigFloat}(0)
        previous=get(env,j,nothing)
        for k in lo:hi
            env[j]=k
            total+=arg(a)
            exact && guard_size(total)
        end
        isnothing(previous) ? delete!(env,j) : (env[j]=previous)
        return total
    end
    if op===:Equal && e.args[3] == 0
        # The coordinate is inv(q) + r with exact rational-complex q and r.
        # For algebraic r ≠ 0, exp(r) and exp(i*r) are transcendental.
        # Each forward wave at -r would make one of those exponentials
        # quadratic over the algebraic numbers if its value were algebraic.
        invhead,offset = call(a,:Add,2) ? (a.args[2],a.args[3]) : (a,0)
        if invhead isa Expr && invhead.head===:call && invhead.args[1] in inverse_wave
            z=test(invhead.args[2]); r=test(offset)
            return iszero(r) && z == (invhead.args[1] in (:Arccos,:Arccosh) ? 1 : 0)
        end
    end
    if op===:Equal || op===:GreaterEqual
        u,v=test(a),test(e.args[3])
        op===:Equal && return u==v
        isreal(u) && isreal(v) || unavailable()
        return real(u)>=real(v)
    end
    if op===:Binomial
        n,k=small_integer(test(a)),small_integer(test(e.args[3]))
        0<=k<=n || unavailable()
        coefficient=binomial(big(n),k)
        return exact ? as_exact(coefficient) : Complex{BigFloat}(coefficient)
    end
    if op===:Factorial
        n=small_integer(test(a))
        n>=0 || unavailable()
        f=factorial(big(n))
        return exact ? as_exact(f) : Complex{BigFloat}(f)
    end
    u=arg(a)
    op===:Re && return real(u)
    op===:Hypergeometric2F1 && return !exact ? gauss_moment(u,arg(e.args[3]),arg(e.args[4]),arg(e.args[5])) : unavailable()
    if op===:ExpIntegralEi
        exact && unavailable()
        v=ComplexF64(u)
        (iszero(v) || abs(v)>128) && unavailable()
        return Complex{BigFloat}(isreal(v) ? expinti(real(v)) : -expint(-v) + im*pi*sign(imag(v)))
    end
    if op in inverse_wave
        !exact && abs(u)<=1024 || unavailable()
        return (op===:Arcsin ? asin : op===:Arccos ? acos : op===:Arcsinh ? asinh : acosh)(u)
    end
    if op in (:Tanh,:Coth,:Tan,:Cot,:Sin,:Cos,:Sinh,:Cosh,:Sqrt)
        !exact && abs(u)<=1024 || unavailable()
        return (op===:Tanh ? tanh : op===:Coth ? coth : op===:Tan ? tan : op===:Cot ? cot : op===:Sin ? sin : op===:Cos ? cos : op===:Sinh ? sinh : op===:Cosh ? cosh : sqrt)(u)
    end
    op===:Exp && return !exact && abs(u)<=256 ? exp(u) : unavailable()
    op===:Hypergeometric1F1 && return !exact ? kummer_one(u,arg(e.args[3]),arg(e.args[4])) : unavailable()
    op===:Negate && return -u
    if op===:Abs
        exact && !isreal(u) && unavailable()
        return isreal(u) ? abs(real(u)) : abs(u)
    end
    op===:Ln && return !exact && !iszero(u) ? log(complex(u)) : unavailable()
    if op===:Power
        n=test(e.args[3])
        isreal(n) && abs(n)<=limit || unavailable()
        if isinteger(real(n))
            exponent=small_integer(n)
            iszero(u) && exponent<0 && unavailable()
            z=u^exponent
        else
            (exact || iszero(u)) && unavailable()
            z=u^BigFloat(real(n))
        end
    else
        v=arg(e.args[3])
        z=if op===:Add
            u+v
        elseif op===:Subtract
            u-v
        elseif op===:Multiply
            u*v
        elseif op===:Divide && !iszero(v)
            u/v
        else
            unavailable()
        end
    end
    exact ? guard_size(z) : z
end

function evaluator(text::AbstractString,names)
    startswith(text,"Which(") && occursin("Sum(",text) || return nothing
    ncodeunits(text)<=262144 || error("Excessive affine candidate length")
    tree=Meta.parse(text)
    validate(tree,Set(names),Set{Symbol}(),0,Ref(0)) || error("Unsupported affine candidate syntax")
    function at(point)
        setprecision(256) do
            env=Dict{Symbol,Number}(point)
            z=try
                evaluate(tree,env,Ref(250000))
            catch err
                err isa Unavailable && return nothing
                rethrow()
            end
            v=ComplexF64(z)
            isfinite(v) ? v : nothing
        end
    end
end
end

affine_reference_evaluator(candidate,names) = AffineReference.evaluator(candidate,names)
