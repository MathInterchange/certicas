using Test
include("affine-reference.jl")

@testset "factorial moments and degree-zero resonances" begin
    function moment(head, companion, sign, derivative_sign)
        function section(i)
            k="Add(Multiply(2,j),$i)"
            d="Add(Add(1,m),Multiply(n,$k))"
            z="Multiply(b,Power(x,n))"
            term="Divide(Multiply(Power($sign,j),Which(Equal($k,0),1,True,Power($z,$k))),Factorial($k))"
            resonance="Which(Equal($d,0),Divide(Ln(Power(x,2)),2),True,Divide(1,$d))"
            "Sum(Multiply($term,$resonance),Limits(j,0,PositiveInfinity))"
        end
        even="Multiply($head(a),$(section(0)))"
        odd="Multiply(Multiply($derivative_sign,$companion(a)),$(section(1)))"
        "Which(Equal(x,0),0,True,Multiply(Multiply(x,Power(Multiply(g,x),m)),Add($even,$odd)))"
    end
    for (name,companion,sign,ds,f) in (("Sin","Cos",-1,1,sin),("Cos","Sin",-1,-1,cos),
                                        ("Sinh","Cosh",1,1,sinh),("Cosh","Sinh",1,1,cosh))
        expr=moment(name,companion,sign,ds)
        F=affine_reference_evaluator(expr,[:a,:b,:g,:m,:n,:x])
        for (x,m,n,g) in [(-1.3,-1,0,1.0),(-0.75,-3,1,1.0),(0.5,-5,2,1.0),(0.4,2,0.5,0.0),
                          (0.32,1,1.5,2.0),(-0.63+0.125im,1,2,-1)]
            at(z)=F(Dict(:a=>0.7,:b=>1.2,:g=>g,:m=>m,:n=>n,:x=>z))
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ (g*x)^m*f(0.7+1.2*x^n) rtol=2e-8 atol=2e-8
        end
        bad=replace(expr,"Factorial(Add(Multiply(2,j),0))"=>"Factorial(j)")
        @test isnothing(affine_reference_evaluator(bad,[:a,:b,:g,:m,:n,:x])(Dict(:a=>0,:b=>1,:g=>1,:m=>0,:n=>1,:x=>1)))
    end
end
