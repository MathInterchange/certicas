using Test
include("affine-reference.jl")
@testset "symbolic beta moments on both signs, at resonance and with a stationary phase" begin
    producer="""
      import {parametricCircularBeta} from './cas/parametric-circular-beta.ts';
      import {printCandidate} from './benchmarks/reference.mjs';
      const t=['Multiply','d','x'],s=['Sin',t],c=['Cos',t],p=(w,e)=>['Power',w,e];
      const ps=['d','m','n'];
      for(const f of [['Divide',p(s,'m'),p(c,2)],p(['Multiply',2,p(['Cot',t],'m')],'n')])
        console.log(printCandidate(parametricCircularBeta(f,ps).value(),ps));
    """
    formulas=split(chomp(read(Cmd(`node --input-type=module -e $producer`;dir=dirname(@__DIR__)),String)),'\n')
    H(a,b,c,z)=real(AffineReference.gauss_moment(Complex{BigFloat}.((a,b,c,z))...))
    # Independent Simpson quadrature of Euler's F1 integral for (alpha,gamma)=(1,2).
    function appell(alpha,b,d,gamma,u,v)
        @assert alpha==1 && gamma==2
        f(t)=(1-t*u)^(-b)*(1-t*v)^(-d)
        N=256
        (f(0)+f(1)+sum((isodd(i) ? 4 : 2)*f(i/N) for i in 1:N-1))/(3N)
    end
    for (i,str) in enumerate(formulas)
        F=eval(:((x,d,m,n,Hypergeometric2F1,AppellF1)->$(Meta.parse(str))))
        for (x,d,m,n) in [(.65,1.,1.5,2.),(.75,1.,-1.,1.),(.7,1.,-3.,2.),(-.8,1.,3.,1.),(.65,-1.,-1.,-1.),(2.4,1.,2.,-1.)]
            at=z->Base.invokelatest(F,z,d,m,n,H,appell)
            expected=i==1 ? sin(d*x)^m/cos(d*x)^2 : (2*cot(d*x)^m)^n
            @test (at(x+1e-5)-at(x-1e-5))/(2e-5) ≈ expected atol=1e-7 rtol=2e-6
        end
        if i==1
            at=z->Base.invokelatest(F,z,0.,2.,1.,H,appell)
            @test at(2.)==0
        end
    end
end
