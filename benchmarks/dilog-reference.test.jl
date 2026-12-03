using Test
include("dilog-reference.jl")

@test candidate_dilog(-1 + 0.0im) ≈ -π^2 / 12
@test candidate_dilog(0.5 + 0.0im) ≈ π^2 / 12 - log(2)^2 / 2
@test_throws ErrorException candidate_dilog(2.0 + 0im)
for z in (-0.133 + 0im, -12.7 + 0.3im, 1.1 + 0.3im), h in (1e-5, 1e-5im)
    @test (candidate_dilog(z+h) - candidate_dilog(z-h))/(2h) ≈ -log1p(-z)/z rtol=2e-8
end
