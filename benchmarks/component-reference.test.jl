using Test
include(joinpath(@__DIR__, "component-reference.jl"))
archive=joinpath(@__DIR__,"results","comparison.jsonl")
reader = """
import fs from 'node:fs';
import {integrate} from './cas/integrate.ts';
import {printCandidate} from './benchmarks/reference.mjs';
for (const line of fs.readFileSync(process.argv[1],'utf8').trim().split('\\n')) {
    const row=JSON.parse(line);
    if(row.family==='H' && row.index===27 && row.mode==='kernel') {
        const {value}=await integrate(row.input,{parameters:row.parameters});
        console.log(printCandidate(value,row.parameters));
        break;
    }
}
"""
cmd=Cmd(`node --input-type=module -e $reader $archive`; dir=dirname(@__DIR__))
evaluate=ComponentReference.evaluator(chomp(read(cmd,String)))
params=Dict(:a => 1, :b => 1, :c => 1, :d => -1, :e => 1, :f => 0, :n => 1, :p => -1, :q => -1)
at(x)=evaluate(merge(params, Dict(:x=>x)))
@test at(-2)==0
@test at(2)==0
for x in (-2.4,-1.7,-0.6,-0.1,0.0,0.2,0.6,1.8,2.3)
    h=1e-5
    @test (at(x+h)-at(x-h))/(2h) ≈ 1/(1-x^2) rtol=2e-8
end
positive=merge(params,Dict(:d=>3,:p=>2,:q=>1,:n=>2))
atsector(z)=evaluate(merge(positive,Dict(:x=>z)))
@test atsector(1)==0
for z in (0.57+0.125im,0.78-0.18im), h in (1e-5,1e-5im)
    @test (atsector(z+h)-atsector(z-h))/(2h) ≈ (1+z^2)^2*(1+3z^2) rtol=2e-8
end
@test ComponentReference.component_power(-8,1//3) ≈ -2
@test ComponentReference.component_power(-8,2//3) ≈ 4
@test !isreal(ComponentReference.component_power(-8,1//2))
# The pole is algebraic; a rounded evaluation of (cuberoot(2))^3 need not
# return exactly 2. The positive outer cell starts one unit beyond this cut.
cubic=merge(params,Dict(:a=>-2,:b=>1,:c=>1,:d=>0,:n=>3,:p=>-1,:q=>0))
h=cbrt(2)+1
@test abs(evaluate(merge(cubic,Dict(:x=>h)))) < 1e-14
