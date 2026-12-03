# Special functions and their regular charts

The MathJSON heads below take exact parameters. The derivative checker differentiates the argument while holding the parameters fixed. Its two named premises require a common regular principal sheet for the input and result. A consumer must discharge these premises on the requested domain to claim an unconditional result.

| Head | Definition and branch | Evaluation |
| --- | --- | --- |
| `EllipticF(phi,m)`, `EllipticE(phi,m)` | Integrate the reciprocal or the first power of the principal square root of `1 − m sin²(t)` from 0 to the amplitude phi. The amplitude derivative is the endpoint integrand. Here m is the parameter. For a reference using algebraic endpoint z and modulus k the local substitution is phi = asin(z), m = k². | Binary64 real interval quadrature for |phi| ≤ 1 and |m| ≤ 4 when each quadrature panel separates the positive root. Complex ball integration uses the straight principal chart. [Legendre integrals](https://dlmf.nist.gov/19.2) |
| `HypergeometricPFQ(List(a…),List(b…),z)` | The regular power series at zero has constant coefficient 1 and coefficient ratio ∏(aᵢ+n)/((n+1)∏(bⱼ+n)). Differentiation shifts each parameter by one and multiplies by ∏aᵢ/∏bⱼ. | Real interval summation bounds the omitted terms by a geometric tail. The complex evaluator uses the principal power-series chart. Both support p ≤ q+1. The derivative checker accepts positive rational denominator parameters. [Generalized hypergeometric functions](https://dlmf.nist.gov/16.2) |
| `Polygamma(n,z)` | The (n+1)-th derivative of log Γ(z). On Re(z)>0, positive orders equal (−1)^(n+1) n! Σ(z+k)^(−n−1), k ≥ 0. Differentiation raises the order. | The browser encloses orders 1–32 on positive real intervals by bounding the tail by integrals. The complex ball evaluator supports orders 0–256 on the right half-plane. [Polygamma](https://dlmf.nist.gov/5.15) |
| `RootSum(List(c₀,…,cₙ),Function(g,r))` | Finite sum of g(r) over the distinct complex roots of a fixed square-free polynomial with rational coefficients in ascending order. Differentiation acts inside the sum. A log in g takes the principal branch on its declared chart. | The browser takes a disjoint sign-changing bracket per degree on all-real simple-root charts and encloses each summand. The complex ball verifier isolates all roots and checks each summand on that chart. F639 reduces to this elementary sum of logs. |

The pure TypeScript interval entry point is `encloseSpecial(request)` in `cas/special-interval.ts`. For a real root sum, call `encloseRootSum(expression, brackets, variables)` with interval-valued free variables. Uncovered charts and exhausted tail budgets raise an error. Reproduction of the complex enclosures uses python-flint via the benchmark environment.

A named special function in a reference answer gives no non-elementarity certificate for its input. F67, F400 and F614 have certified reductions on their stated parameter charts. The pinned workload has zero real source stencils for each. All three are recorded as mathematically proven and numerically ungraded. F629 now has a convergent Laurent-series primitive on a punctured real interval.

| Case | Reduction and scope | Supplemental derivative probe |
| --- | --- | --- |
| F67 | On the chart 0<m<1 and |qx|<1, put u=qx. The integrand reduces to a constant times the derivative of E(asin u ∣ m). The differential on the smooth elliptic curve has two double poles and vanishing residues. Its odd part admits no meromorphic primitive with the required pole orders. | x=1/4, a=c=1, b=3 |
| F400 | Set v=2(a+bx). Two sine-power recurrences give F(v/2−π/4 ∣ 2). The chart |v/2−π/4|<1/2 selects the positive root and b≠0 permits the substitution. Chebyshev’s criterion applied after u=cos v proves non-elementarity. | x=1/4, a=1/2, b=1 |
| F614 | Set s=bx, b≠0. Repeated integration by parts reduces the even power to Fresnel C or S. The antisymmetric term C sin−S cos integrates to a difference of two entire ₂F₂ functions. The proof of non-elementarity is over the elementary functions of x. The integrand divided by its elementary weight is Fresnel C. | x=3/4, b=3/2 |
| F629 | For u=a+bx away from polygamma poles and x≠0, ζ(2,u)=ψ₁(u). Two integrations by parts give −ψ₁(u)/(2x²)−bψ₂(u)/(2x)+(b²/2)∫ψ₃(u)/x dx. The remaining 1/x weight prevents another order-lowering polygamma derivative rule. The pinned reference leaves that integral open. For b=0 the first term suffices. The kernel instead integrates the Laurent coefficients about zero (below). | The pinned reference excludes a closed-form grade. |

All three supplemental probes compared two finite-difference scales to the source integrand. The trace checker uses the analytic identities and the declared domains.

## Logarithmic integral

For real x>0 and x≠1, `LogarithmicIntegral(x)` is li(x)=Ei(log x), using the Cauchy principal value above 1. Its derivative is 1/log x. Let w=Log(z) on the principal logarithm chart. The complex evaluator uses γ + Log(w²)/2 + Σ wᵏ/(k·k!) for k≥1. The principal logarithm of w² continues the real value from each component. The domain excludes the cut of Log(z) and the imaginary axis in the w-plane. This specifies the additive constant on each sheet. Browser interval evaluation bounds the tail geometrically on real intervals with |log x|≤32. Intervals that cannot separate x from 1 are rejected. [Definitions](https://dlmf.nist.gov/6.2) · [Convergent series](https://dlmf.nist.gov/6.6)

In F9 the elementary correction is (Log((x+log x)²)−Log((x−log x)²))/4. Its real components are separated by the positive root of x+log x=0 and by x=1. The kernel checks the derivative by polynomial cross multiplication and separately binds a non-elementarity assessment to the original input. With t=log x the remainder is exp(t)/t. A rational solution of R′+R=1/t would have to be either regular at zero or have a pole there. The former gives no pole, and a pole of order m gives order m+1. Both contradict the required simple pole. [Liouville's exponential criterion, §6](https://www.cs.ru.nl/~freek/courses/mfocs-2012/risch/Integration%20in%20Finite%20Terms--Maxwell%20Rosenlicht.pdf)

### Shifted trigamma divided by a cubic monomial

For F629 take real a>0, b≠0 and 0<x<a/|b|. In the pole series for ζ(2,a+bx), expansion of each denominator gives coefficient (−b)^k(k+1)ζ(k+2,a) at degree k. After division by x³ the first three primitives are −ζ(2,a)/(2x²), 2bζ(3,a)/x and 3b²ζ(4,a)log(x). The remaining primitive is the explicit MathJSON sum

```text
b² Σ(j ≥ 1) (j+3) ζ(j+4,a) (−bx)^j / j .
```

With ρ=|bx|/a, the tail beyond j=N has absolute value at most 4b²ζ(4,a)ρ^(N+1)/(1−ρ). This gives normal convergence on compact subintervals and a computable Arb enclosure. For larger arguments the evaluator shifts the Hurwitz parameter before applying this bound. The grader excludes the reference for this case.

The non-elementarity claim is over C(x). The identity ζ(2,z)=(log Γ(z))″ and Hölder’s theorem imply that an elementary primitive is impossible for b≠0. The question of a finite expression over a field already containing polygammas remains open. [Bank and Kaufman, *An Extension of Hölder’s Theorem Concerning the Gamma Function*](https://da.lib.kobe-u.ac.jp/da/kernel/0100498983/0100498983%20in%20infty%20PDF.pdf)

For arbitrary real a, nonzero b and x, exclude precisely the poles where a+bx is a nonpositive integer. The kernel emits `HurwitzPolePrimitive(a,b,x)`. Put z=bx. Choose K≥0 so that a+K>2|z| and a+K>0. Apply the local series above at a+K, using log|x|. For each k<K add the following primitive of the individual pole with A=a+k.

```text
A ≠ 0: −1/(2A²x²) + 2b/(A³x)
       + (b²/A⁴) (3 log|x| − 3 log|1+z/A| + 1/(1+z/A) − 1).
A = 0: −1/(4b²x⁴).
```

Differentiation gives 1/[x³(A+bx)²]. The constant −1 in the parentheses makes the analytic part start at degree one. Removing another pole therefore preserves the normalized value wherever both tail expansions converge. On each connected real component, one can add an independent constant. The evaluator bounds the shifted tail by the same geometric estimate. It declines intervals enclosing poles and reports exhaustion if it needs more than 4,096 shifts or 512 tail terms. [Hurwitz shift identity, DLMF 25.11.3](https://dlmf.nist.gov/25.11.E3)

### Taylor series for an analytic quotient

`QuotientTaylorSeries(P,Q,anchors,z)` stores a convergent expansion with coefficient variable x in P and Q and a separate evaluation argument z. The coefficients pⱼ and qⱼ are obtained by arithmetic on the Taylor series of the two supplied expressions around a regular centre. With q₀≠0, series division determines c₀=p₀/q₀ and cⱼ=(pⱼ−Σₖ₌₁ʲ qₖcⱼ₋ₖ)/q₀. Integration gives the coefficient cⱼ/(j+1) of degree j+1. The series has zero constant at each fixed anchor. With multiple anchors its value is the average of the continued primitives.

The premise `RegularQuotientSegments(P,Q,anchors,z)` requires holomorphic numerator and denominator on a neighbourhood of each straight anchor segment with Q nonzero throughout. Subdivide a segment and use t∈[0,1] on each piece of displacement h. An Arb enclosure of |P/Q|≤M on |t|≤2 gives the absolute tail bound 2|h|M·2⁻ᴺ after the first N terms. Each disk checks the logarithm and root branches of the submitted expressions. A path through a pole fails the premise. For an exponential-integral numerator the Taylor coefficients follow from the order-lowering derivative of Eₙ. [DLMF, generalized exponential integral](https://dlmf.nist.gov/8.19#v)
