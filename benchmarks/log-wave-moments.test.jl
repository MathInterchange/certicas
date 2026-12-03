using Test
include("affine-reference.jl")
@testset "logarithmic moments at and across the anchor and zero-degree resonance" begin
    producer="""
      import {logWaveMoments} from './cas/log-wave-moments.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const h of ['Sin','Cos','Sinh','Cosh','Exp']) {
        const L=['Ln',['Multiply','b','x']], z=['Multiply','a',['Power','x','n']];
        const f=['Multiply',['Multiply',['Power','x','m'],[h,['Multiply',z,L]]],L];
        const ps=['a','b','m','n']; console.log(printCandidate(logWaveMoments(f,ps).value(),ps));
      }
    """
    for (str,f) in zip(split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n'),(sin,cos,sinh,cosh,exp))
        F=affine_reference_evaluator(str,[:a,:b,:m,:n,:x])
        for (x,b,m,n) in [(.5,2.,-1.,0.),(.4,2.,-3.,2.),(-1.3,-1.2,-2.,1.),(.6,1.3,1.4,-1.7),(.6+.1im,1.3,1.,2.)]
            at(z)=F(Dict(:a=>.7,:b=>b,:m=>m,:n=>n,:x=>z))
            expected=x^m*f(.7*x^n*log(b*x))*log(b*x)
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ expected atol=2e-8 rtol=2e-7
        end
    end
end
@testset "finite logarithmic moments on positive and negative rays" begin
    producer="""
      import {logWaveMoments} from './cas/log-wave-moments.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      const L=['Ln',['Multiply','b','x']];
      for(const h of ['Sin','Cos','Sinh','Cosh','Exp']) console.log(printCandidate(logWaveMoments(['Multiply',L,[h,['Multiply',['Multiply','a','x'],L]]],['a','b']).value(),['a','b']));
    """
    for (str,f) in zip(split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n'),(sin,cos,sinh,cosh,exp))
        F=affine_reference_evaluator(str,[:a,:b,:x])
        for (x,b) in [(.5,2.),(.25,.01),(-.8,-1.2),(.6+.2im,1.3)]
            at(z)=F(Dict(:a=>1.3,:b=>b,:x=>z))
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ log(b*x)*f(1.3*x*log(b*x)) atol=2e-8 rtol=2e-7
        end
    end
end
