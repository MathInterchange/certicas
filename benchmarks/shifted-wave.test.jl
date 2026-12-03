using Test
include("affine-reference.jl")

@testset "differentiate submitted quadratic moments at ordinary, resonant and stationary weights" begin
    repo=dirname(@__DIR__)
    producer="""
      import {shiftedWave} from './cas/shifted-wave.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      const params=['a','b','c','d','e','m'], U=['Add','d',['Multiply','e','x']];
      const P=['Add',['Add','a',['Multiply','b','x']],['Multiply','c',['Power','x',2]]];
      for(const h of ['Sin','Cos','Sinh','Cosh']){
        const f=['Multiply',['Power',U,'m'],[h,P]];
        console.log(printCandidate(shiftedWave(f,params,true).value(),params));
      }
    """
    printed=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=repo),String)),'\n')
    for (str,wave) in zip(printed,(sin,cos,sinh,cosh))
        names=[:a,:b,:c,:d,:e,:m,:x]
        eval=affine_reference_evaluator(str,names)
        for (x,m,d,e,c) in [(.43,-2.,1.,0.7,.3),(-1.6,-2.,1.,1.,.4),(.45+.12im,-2.,.7,1.,.3),(0.23,1.3,1.0,0.7,0.3),(-0.75,-1,0.,1.,0.4),(0.4,-3,0.5,-1.,-.6),
                             (-1.,2.,1.,1.,0.4),(0.3,-1.,-2.,0.,0.7),(.4,2.,0.7,1.,0.),
                             (0.25+.125im,1.,1.,0.7,.3)]
            at(z)=eval(Dict(:a=>0.25,:b=>0.4,:c=>c,:d=>d,:e=>e,:m=>m,:x=>z))
            expected=(d+e*x)^m*wave(0.25+0.4*x+c*x^2)
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ expected atol=1e-7 rtol=2e-7
        end
        bad=replace(str,"Binomial("=>"Add(")
        @test isnothing(affine_reference_evaluator(bad,names)(Dict(k=>1.0 for k in names)))
    end
end

@testset "finite harmonic expansion of weighted products on the circle and hyperbola" begin
    repo=dirname(@__DIR__)
    producer="""
      import {harmonicMoments} from './cas/harmonic-moments.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const [s,c] of [['Sin','Cos'],['Sinh','Cosh']]) for(const i of [1,2]){
        const phase=['Add','a',['Multiply','b','x']], weight=['Power',['Add','d',['Multiply','e','x']],'m'];
        const f=['Multiply',weight,['Multiply',['Power',[s,phase],i],['Power',[c,phase],2]]];
        console.log(printCandidate(harmonicMoments(f,['a','b','d','e','m']).value(),['a','b','d','e','m']));
      }
    """
    printed=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=repo),String)),'\n')
    for (row,(s,c,i)) in zip(printed,[(sin,cos,1),(sin,cos,2),(sinh,cosh,1),(sinh,cosh,2)])
        F=affine_reference_evaluator(row,[:a,:b,:d,:e,:m,:x])
        for e in (0.,0.7)
            x=.4; h=1e-5; phase=0.25+.3x
            at(z)=F(Dict(:a=>.25,:b=>.3,:d=>.8,:e=>e,:m=>-1.,:x=>z))
            @test (at(x+h)-at(x-h))/(2h) ≈ s(phase)^i*c(phase)^2/(.8+e*x) atol=1e-7
        end
    end
end

@testset "inverse coordinate moments keep principal branches and the zero-slope answer" begin
    repo=dirname(@__DIR__)
    producer="""
      import {inverseWaveSubstitution} from './cas/inverse-wave-substitution.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const h of ['Arcsin','Arccos','Arcsinh','Arccosh']) {
        const f=['Multiply',['Power','x',2],['Power',['Add','a',['Multiply','b',[h,['Multiply','c','x']]]],'m']];
        const ps=['a','b','c','m'];
        console.log(printCandidate(inverseWaveSubstitution(f,ps).value(),ps));
      }
    """
    printed=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=repo),String)),'\n')
    for (str,wave) in zip(printed,(asin,acos,asinh,acosh))
        F=affine_reference_evaluator(str,[:a,:b,:c,:m,:x])
        for (c,x) in (wave===acosh ? ((1.,1.4),(-1.,-1.8)) : ((0.,.3),(1.2,.3),(-1.,.4)))
            for (a,b,m) in ((1.2,0.,.5),(1.3,1.,-1.))
                at(z)=F(Dict(:a=>a,:b=>b,:c=>c,:x=>z,:m=>m))
                @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ x^2*(a+b*wave(c*x))^m atol=1e-7
            end
        end
    end
end
