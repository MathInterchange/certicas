using Test
using SpecialFunctions: erf, erfc, erfi, expinti, sinint, cosint

# Used only to evaluate the submitted real function on the finite test range.
function simpson(f, x)
    n = 1024
    h = x/n
    h/3 * (f(0.) + f(x) + sum((isodd(i) ? 4 : 2)*f(i*h) for i in 1:n-1))
end
FresnelC(x) = simpson(t -> cospi(t^2/2),x)
FresnelS(x) = simpson(t -> sinpi(t^2/2),x)
Shi(x) = simpson(t -> iszero(t) ? 1. : sinh(t)/t, x)
Chi(x) = Base.MathConstants.eulergamma + log(x) + simpson(t -> iszero(t) ? 0. : 2*sinh(t/2)^2/t, x)
const Ei, Si, Ci = expinti, sinint, cosint

@testset "differentiate named primitives including the stationary and logarithmic branches" begin
    producer = """
      import {namedIntegral} from './cas/named-integral.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      for(const h of ['SinIntegral','CosIntegral','SinhIntegral','CoshIntegral','FresnelC','FresnelS','Erf','Erfc','Erfi','ExpIntegralEi','EiSquared']){
        for(const log of [false,true]){
          const z=['Add','a',['Multiply','b',log?['Ln',['Power','x',2]]:'x']];
          const g=h==='EiSquared'?['Power',['ExpIntegralEi',z],2]:[h,z];
          const input=log?['Divide',g,'x']:g;
          const p=namedIntegral(input,['a','b']);
          console.log([input,p.value()].map(f=>printCandidate(f,['a','b'])).join('\\t'));
        }
      }
    """
    formulas = split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n')
    @test length(formulas) == 22
    for line in formulas
        f, F = map(s -> eval(:((x,a,b) -> $(Meta.parse(s)))), split(line,'\t'))
        for x in (-0.7,0.5), b in (0.,0.4)
            a=1.5
            at(g,y) = Base.invokelatest(g,y,a,b)
            @test (at(F,x+1e-5)-at(F,x-1e-5))/(2e-5) ≈ at(f,x) rtol=2e-7 atol=1e-7
        end
    end
end
