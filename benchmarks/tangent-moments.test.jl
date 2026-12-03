using Test
include("affine-reference.jl")
@testset "differentiate conjugate pole moments on both signs and the exceptional parameters" begin
    producer="""
      import {tangentMoments} from './cas/tangent-moments.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const name of ['Tan','Cot','Tanh','Coth']){
        const t=[name,['Add','h',['Multiply','s','x']]], base=['Add','a',['Multiply','b',t]];
        const p=['Add','A',['Power',t,2]],input=['Multiply',['Power',base,'m'],p];
        const params=['a','b','m','A','s','h'];
        console.log(printCandidate(tangentMoments(input,params).value(),params));
      }
    """
    for (str,wave) in zip(split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n'),(tan,cot,tanh,coth))
        F=affine_reference_evaluator(str,[:a,:b,:m,:A,:s,:h,:x])
        for (a,b,m,s,x) in [(1.,.4,1.3,1.,.3),(-4.,.7,-1.,1.,.7),(-5.,.8,-3.,1.,.8),(1.,0.,1.5,1.,.3),(1.,.8,1.5,0.,.3),(.8,2.,-.4,1.,.75),(.8,2.,3.,1.,.75+.12im),(1.,1.,-2.,1.,.25),(-1.,1.,2.,1.,-.7),(2.,-1.,-1.,1.,-1.6)]
            t=wave(.4+s*x)
            at(v)=F(Dict(:a=>a,:b=>b,:m=>m,:s=>s,:h=>.4,:A=>2.,:x=>v))
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ (a+b*t)^m*(2+t^2) rtol=2e-7 atol=1e-7
        end
    end
end
@testset "elementary reciprocal with coincident exponential coefficients" begin
    producer = """
      import {tangentMoments} from './cas/tangent-moments.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const h of ['Tanh','Coth']){
        const t=[h,['Add',1,['Multiply','s','x']]];
        const f=['Divide',1,['Add','a',['Multiply','b',t]]];
        console.log(printCandidate(tangentMoments(f,['a','b','s']).value(),['a','b','s']));
      }
    """
    formulas=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n')
    for (str,wave) in zip(formulas,(tanh,coth))
        F=eval(:((x,a,b,s)->$(Meta.parse(str))))
        for (x,a,b,s) in [(.2,2.,1.,1.),(-.3,1.,1.,-2.),(.1,2.,-2.,1.),(-1.,1.,0.,0.),(.3,0.,1.,2.)]
            at(z)=Base.invokelatest(F,z,a,b,s)
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ 1/(a+b*wave(1+s*x)) rtol=2e-7
        end
    end
end
