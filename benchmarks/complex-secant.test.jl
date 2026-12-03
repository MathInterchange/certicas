# Replay the serialized candidate on complex charts independently of the CAS
# and of the real-only F296/F297 grader. Read the actual archived candidates.
using Test
include(joinpath(ENV["BENCHMARK_CHECKOUT"], "lib/mapleish.jl"))
const params=Dict(:a=>1.7,:c=>0.4,:d=>1.1,:e=>0.7)
archive=joinpath(@__DIR__,"results","comparison.jsonl")
reader = """const fs=require('node:fs');for(const line of fs.readFileSync(process.argv[1],'utf8').trim().split('\\n')){const r=JSON.parse(line);if(r.family==='F'&&[296,297].includes(r.index)&&r.mode==='kernel')console.log(r.benchmarkEvidence.candidate)}"""
candidates=split(chomp(read(`node -e $reader $archive`,String)), '\n')
@test length(candidates)==2
for (i,candidate) in enumerate(candidates)
    fn=Mapleish.make_evaluator(String(candidate), [:x;collect(keys(params))])
    for z in (0.32+0.12im, -0.5+0.2im, 2.0-0.18im)
        theta=params[:c]+params[:d]*z
        b=params[:a]*(1+im*tan(theta))
        w=params[:e]*sec(theta)
        expected=i==1 ? sqrt(w)*b^(3/2) : b^(5/2)/w^(3/2)
        at(z)=fn(merge(params, Dict(:x=>z)))
        for h in (1e-6,1e-6im)
            @test (at(z+h)-at(z-h))/(2h) ≈ expected rtol=2e-7
        end
    end
end
