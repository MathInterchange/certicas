using Test
include("affine-reference.jl")
@testset "beta derivative on positive and negative quadrants, repeated periods and endpoints" begin
    producer="""
      import {circularBeta} from './cas/circular-beta.ts';
      import {shiftedCircularBeta} from './cas/shifted-circular-beta.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      const t=['Add','h',['Multiply','d','x']],s=['Sin',t],c=['Cos',t];
      const p=(u,n,q)=>['Power',u,['Divide',n,q]];
      for(const f of [['Sqrt',c], ['Multiply',['Sqrt',['Multiply','a',s]],['Sqrt',['Multiply','b',c]]],
        p(['Power',s,2],1,4), ['Multiply',['Sqrt',s],['Power',c,3]], ['Power',['Csc',t],['Divide',3,2]],p(['Tan',t],1,2),p(['Cot',t],3,2)]){
        console.log(printCandidate(circularBeta(f,['a','b','d','h']).value(),['a','b','d','h']));
      }
      for(const w of [s,c]) console.log(printCandidate(shiftedCircularBeta(p(['Add','a',['Multiply','a',w]],5,2),['a','b','d','h']).value(),['a','b','d','h']));
      const sh=['Sinh',t],ch=['Cosh',t];
      for(const f of [p(sh,3,2),['Divide',1,p(['Multiply','a',sh],1,2)],p(['Tanh',t],5,2),p(ch,1,3)]) console.log(printCandidate(circularBeta(f,['a','b','d','h']).value(),['a','b','d','h']));
      const f=p(['Add','a',['Multiply','a',ch]],-3,2);
      console.log(printCandidate(shiftedCircularBeta(f,['a','b','d','h']).value(),['a','b','d','h']));
      for(const order of [-5,9]) console.log(printCandidate(circularBeta(p(['Tan',t],order,2),['a','b','d','h']).value(),['a','b','d','h']));
    """
    formulas=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n')
    H(a,b,c,z)=real(AffineReference.gauss_moment(Complex{BigFloat}.((a,b,c,z))...))
    for (i,str) in enumerate(formulas)
        F=eval(:((x,d,h,a,b,Hypergeometric2F1)->$(Meta.parse(str))))
        for (x,d,h,a,b) in [(.4,1.,.1,2.,1.),(-.3,-1.,.2,1.,2.),(7.,1.,0.,1.,1.),(.2,0.,.5,2.,2.),(2.4,1.,0.,1.,-2.),(-2.3,1.,0.,-2.,-1.)]
            s,c=sincos(h+d*x)
            i>=10 && abs(h+d*x)>3 && continue # Direct Gauss series is bounded near z=1.
            f=try [()->sqrt(c),()->sqrt(a*s)*sqrt(b*c),()->sqrt(abs(s)),()->sqrt(s)*c^3,()->(1/s)^(3/2),()->sqrt(s/c),()->(c/s)^(3/2),()->(a+a*s)^(5/2),()->(a+a*c)^(5/2),()->sinh(h+d*x)^(3/2),()->1/sqrt(a*sinh(h+d*x)),()->tanh(h+d*x)^(5/2),()->cosh(h+d*x)^(1/3),()->(a+a*cosh(h+d*x))^(-3/2),()->tan(h+d*x)^(-5/2),()->tan(h+d*x)^(9/2)][i]() catch; continue end
            at=z->Base.invokelatest(F,z,d,h,a,b,H)
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ f rtol=2e-6 atol=1e-7
        end
        if i==3
            at=z->Base.invokelatest(F,z,1.,0.,1.,1.,H)
            @test at(2pi)-at(0.) ≈ 4real(AffineReference.gauss_moment(Complex{BigFloat}.((.25,.5,1.5,1.))...)) atol=1e-7
            @test abs(at(pi+1e-6)-at(pi-1e-6))<1e-7
        end
    end
end
