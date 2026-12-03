using Test
include("affine-reference.jl")
@testset "real Gauss primitives on central and exterior components" begin
    producer="""
      import {binomialGauss} from './cas/binomial-gauss.ts';import {printCandidate} from './benchmarks/reference.mjs';
      for(const m of [0,1,3]) for(const p of [-3,-1,1]) {
        const f=['Multiply',m?['Power','x',m]:1,['Power',['Add','a',['Multiply','b',['Power','x',4]]],['Divide',p,2]]];
        console.log(printCandidate(binomialGauss(f,['a','b']).value(),['a','b']));
      }
    """
    formulas=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n')
    # Only the local producer supplies expressions in this unit test.
    Hypergeometric2F1(a,b,c,z)=AffineReference.gauss_moment(Complex{BigFloat}.((a,b,c,z))...)
    for ((m,p),str) in zip([(m,p) for m in [0,1,3] for p in [-3,-1,1]],formulas)
        expr=Meta.parse(str)
        fn=eval(:((x,a,b,Hypergeometric2F1)->$expr))
        for (x,a,b) in [(.4,2.,-1.),(-.5,2.,3.),(1.7,-1.,2.),(-1.6,-1.,2.),(.7,0.,2.),(.6,2.,0.)]
            at(z)=Base.invokelatest(fn,big(z),big(a),big(b),Hypergeometric2F1)
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ x^m*(a+b*x^4)^(p/2) rtol=2e-7 atol=1e-7
        end
    end
end

@testset "inverse tangent moments on their real branches" begin
    producer = """
      import {inverseTangentMoments} from './cas/inverse-tangent-moments.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const h of ['Arctan','Arctanh']) for(const u of [['Power','x',3],['Sqrt','x']]) {
        const f=['Multiply',['Add',1,['Power','x',5]],[h,['Multiply','c',u]]];
        console.log(printCandidate(inverseTangentMoments(f,['c']).value(),['c']));
      }
    """
    formulas = split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n')
    H(a,b,c,z)=AffineReference.gauss_moment(Complex{BigFloat}.((a,b,c,z))...)
    for ((arc,k),str) in zip([(f,k) for f in (atan,atanh) for k in (3,1//2)],formulas)
        expr=Meta.parse(str)
        fn=eval(:((x,c,Hypergeometric2F1)->$expr))
        for (x,c) in ((0.3,1.25),(0.85,-0.5),(0.5,0.0),(k==3 ? -0.5 : 0.125,1.2))
            at(y)=Base.invokelatest(fn,big(y),big(c),H)
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ (1+x^5)*arc(c*x^k) rtol=2e-7 atol=1e-7
        end
    end
end

@testset "Gauss moment near the upper end of the disk" begin
    # At z=0.99 the old term cap discarded a converged Float64 candidate.
    z = complex(big"0.99")
    H = AffineReference.gauss_moment(1,1,2,z)
    @test abs(H + log(1-z)/z) < big"1e-32"
end
