using Test
include("appell-reference.jl")

@testset "Appell F1 candidate evaluator" begin
    # Integral of 1/((1-ut)(1-vt)) from t=0 to t=1 in elementary terms.
    for (u,v) in ((0.3,0.75),(-4.0,-1.5),(-0.6+0.4im,-1.8+0.12im))
        @test candidate_appell_f1(1,1,1,2,u,v) ≈ (log(1-v)-log(1-u))/(u-v) rtol=2e-14
    end
    # An independently integrated polynomial, also outside the direct disc.
    for (u,v) in ((0.25,0.5),(-3,-2),(-0.7+0.4im,-1.5+0.2im))
        exact=sum(binomial(2,i)*(-u)^i*binomial(3,j)*(-v)^j/(i+j+1) for i in 0:2 for j in 0:3)
        @test candidate_appell_f1(1,-2,-3,2,u,v) ≈ exact rtol=2e-14
    end
    # Differential identity of the moment, including H537's negative
    # half-integer parameter, verified against the elementary integrand.
    for (s,p,q,b,d) in ((-0.5,-3,1,1.5,1.4),(1.5,0.5,1.5,0.6/1.7,1.1/2.3),(7/3,0.8,1.2,0.6/1.7,1.1/2.3))
        F(z)=z^s*candidate_appell_f1(s,-p,-q,s+1,-b*z,-d*z)/s
        for z in (0.73,1.2,0.57+0.125im)
            h=1e-5
            actual=(F(z+h)-F(z-h))/(2h)
            @test actual ≈ z^(s-1)*(1+b*z)^p*(1+d*z)^q rtol=2e-8
        end
    end
    @test_throws ErrorException candidate_appell_f1(0.5,1,2,0,0.2,0.3)
    @test_throws ErrorException candidate_appell_f1(0.5,1,2,1.5,1.2,0.3)
    @test_throws ErrorException candidate_appell_f1(0.5,1,2,1.5,0.96,0.98)
end
