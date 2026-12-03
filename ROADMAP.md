# Roadmap for a checked computer algebra system

Build an offline TypeScript CAS for Node.js and the browser. Its public API makes the coefficient field, polynomial ring, variables and assumptions explicit. The first competitive goals are complete factorization and integration with checked steps. The longer-term scope includes equations, linear algebra, transforms, distributions and special functions.

## Delivery order by workload

The [scoreboard by family and domain](benchmarks/SCOREBOARD.md) counts executable definitions at the active pin. The former acceptance pin, `1dc996c`, used different E indices. Use the workload revision recorded in each result to identify the problem.

| Order | Workloads and dependencies | Evidence for delivery |
| --- | --- | --- |
| 1 | Common comparison runner, then exact integers (C1–C13, D21) and sparse rational polynomials (B1–B14, E50–E55). | Compare three backends under identical limits. Reconstruct products and certify all required prime or irreducible factors. |
| 2 | Make integration the main effort. F and H contain 1,280 integration requests, before the 23 E integrals and the B/D cases. Start with offline OSR conformance, derivative recognition, rational reduction and guarded substitution. | Report gains separately on F and H. Check parameters, connected domains and endpoints. A numerical agreement may pass the benchmark while the mathematical assessment remains unchecked. |
| 3 | D22 for real assumptions, E56–E62 and E108–E114 for simplification, E24–E33 and D12 for symbolic summation. Interleave exact sums and products with the integration work. | For finite sums check the initial value and first difference. For infinite sums prove convergence and the limiting identity separately. Exercise zeta values and harmonic sums. |
| 4 | Differential equations D8 and E63–E76, model Jacobians E104–E107 and scale I. Use checked matrix and series algorithms for the Jordan case, transforms and special functions. | Check residuals, each datum and the claimed domain. Track the PDE cases and supplemental DAEs independently. |
| 5 | Equations, inequalities, linear algebra and number theory in D/E; G for Gröbner bases and J for RUR. Control theory spans E97–E103. | Check the Routh–Hurwitz inequalities including exceptional parameters, Lyapunov and algebraic Riccati residuals with positivity, Lie brackets and center-manifold residual order. Verify positivity certificates by expansion and document non-SOS arguments separately. |
| Throughout | Exercise A's interface paths and I's memory/time scaling alongside each new algorithm. | Distinguish native FFI measurements from the mathematical workload; publish cold and warm measurements where the adapter implements the requested interface. |

Every pinned declaration now has a disposition in each of the three routes.
The mathematical inventory has 1,519 cases. The interface inventory has
eight JavaScript timing paths and thirteen paths that require a different
interface. The scoreboard excludes interface timings from mathematical
coverage.

The native kernel passes every B, E and I workload with a certificate. All
23 D requests have independently checked answers. D2 returns both periodic
solution families. The pinned list grader expects individual values and
cannot evaluate the complete infinite set.

Run `node benchmarks/integration-priorities.mjs --unsupported` to list each
unsupported F/H index once by integrand class. Run the same command without
the flag to rank repeated expression shapes. The `--circular-shapes` option lists overlapping circular features and their workload indices. Use the live counts in the
[scoreboard](benchmarks/SCOREBOARD.md) when selecting the next batch.

| Workloads | Verified coverage and next obligation |
| --- | --- |
| Circular and hyperbolic functions | Laurent and finite harmonic expansions cover integer powers of either parity. The rational differential-field solver matches overlapping half-angle charts and checks any increment over one period. Hermite reduction and algebraic logarithmic residues give component-wise real primitives. Descent to a single wave with a parametric quadratic denominator checks degree drops and coalescing poles. The exponential coordinate covers the real hyperbolic line. Shifted-power moments allow quadratic phases, zero slopes and logarithmic resonances. The tangent and cotangent coordinates now also carry shifted real powers and handle resonant pole moments. Logarithmic phases have a checked expansion for positive log arguments. Rational sine and cosine powers now have beta certificates, with Chebyshev classification and matching at admissible quadrant boundaries. A source pole permits symbolic degrees via Gauss and interior Appell moments. Next cover polynomially weighted parameter powers and shifted binomials in the same angle. The six logarithmic-phase and six quadratic-phase workloads now pass with endpoint logarithmic moments and regular component anchors. Next extend the parameter field beyond quadratic denominators, including specialized factorizations. |
| Powered circular products on a regular chart | Taylor coefficients solve the logarithmic differential equation for the powered factors. Match the finite one-sided primitive limits at admitted real zeros and retain source poles. Audit every usable real stencil and the requested complex stencil. Individual results and component anchors appear in the [121-case report](benchmarks/results/wave-domain-report.tsv). |
| Real powers of squared waves | Half-integer powers of a scaled even wave power reduce to a Laurent primitive when the absolute-value multiplier is constant on each retained component. F316 includes the zeros of tangent. F343 and F380 exercise both signs of secant and cosecant. Extending to an admitted sign change, as in F410, requires matching the integration constants at each zero. |
| Inverse circular and hyperbolic functions | For polynomial moments of affine arcsine, arccosine, inverse hyperbolic sine and inverse hyperbolic cosine, check the derivative on the real branch and its one-sided value at admitted endpoints. For a real power of an affine function of the inverse angle, substitute the angle itself and integrate its signed trigonometric or hyperbolic differential. The receipt includes any monomial weight, the stationary case and the real branch. For tangent and hyperbolic tangent inverses, polynomial weights now admit monomial arguments with positive integer or half-integer degree. Next cover other rational weights and non-affine arguments, with branch and pole checks. |
| Real radicals and named functions | Three Euler charts, centered half-angle charts and successive affine radical inversions give rational pullbacks on the stated real intervals. All three Chebyshev integer criteria have checked substitutions, and nonresonant Gauss moments cover further binomial powers. The next algebraic target is to reduce more cubic and quartic differentials before introducing elliptic functions. An irreducible curve needs a derivative certificate for its chosen elliptic form. [Radical inventory](benchmarks/results/radical-inventory.tsv) |
| Rational functions with parameters | The 23 formerly unsupported rational/polynomial F/H cases pass with their domain certificates. Exact finite pole expansions specialize degree, cancellation and multiplicity. Extend numerical evaluation of rationalizing charts from rational to real algebraic coefficients while preserving isolated roots. |
| Mixed logarithmic and inverse moments | Affine log weights give paired dilogarithm and trilogarithm moments on the checked branches. Finite polylogarithm ladders now cover higher powers against a logarithmic binomial, and grouped polynomial moments handle mixed logarithms of several polynomials. Next treat logarithmic amplitudes coupled to non-polynomial algebraic coordinates and source poles. Measure each against the original parameterized workload. |
| H7, H8, H166 | The unrestricted primitive uses the product of the affine base and the original power. Positive dilation verifies each admitted nonzero component. At a zero of the base the difference quotient checks each admitted side. The exponent −1 and stationary slopes have separate branches. A submission using a shifted power still has positive-base and integer-exponent receipts. |
| H27, H34, H76, H155, H160, H224, H527, H528, H536, H537, H541, H545, H546 | The ordinary request now emits an anchored binomial primitive on the real components, with finite limits matched at admitted zeros and separate constants at poles. The complex branch uses a principal Lauricella series on its checked sector. All thirteen pass with bound domain receipts, including the general parameter samples. |
| H72, H73, H116, H175, H183, H184 | Certified for unrestricted exponents using direct and reciprocal Gauss series on the two sides of the source pole. Regression cases cover constant slopes, zero offsets and coincident poles. |
| F174, H83, H121, H208, H209 | Certified by retaining the original logarithm power in the Kummer primitive, including admitted zeros and integer and resonant branches. |
| F85 | The finite polynomial in the common monomial gives a checked finite sum with every logarithmic resonance included. |

For G, the multi-prime and shared sparse pivot experiments now have [measurements for all sixteen open inputs](benchmarks/results/modular-trials.jsonl). G5 passes by exact dimension and ideal inclusions. G15 now passes by a localized dimension certificate with the fixed bit budget. G29 still needs a bounded rational certificate. On G8, G10, G18 and G22 compare symbolic preprocessing costs before increasing the batch size.

Within E, the symmetric-square identity certifies E14. E23 now classifies
finite real convergence for every positive amplitude and certifies its value
on the finite branch. The complete partial value has that exact domain, and all 14 E definite integrals now pass with certificates. E67 now covers repeated-root Euler–Cauchy equations
with polynomial forcing in the logarithmic coordinate. E64 covers both real
half-lines for the half-order Bessel equation and classifies all classical
solutions on intervals containing zero. E69–E70 check the Gaussian homogeneous
family and polynomial forcing with rational initial data. E65 and E71 cover Riccati equations with monomial forcing
on each interval between consecutive poles. E66 includes the zero branch of the logarithmic-derivative equation. E72 and E73 check both nonlinear oscillators for every real release angle or displacement.
All 14 E differential equations pass with a certificate. All four
periodic Jacobian tasks have an exact native result. All ten E sums and
products now pass with certificates, including harmonic and inverse-binomial
series. D4, E88 and E94 verify forward Laplace transforms on complex half-planes.
D5, E89, E90 and E95 check causal inverse transforms, including the delayed
step and the Bessel kernel. E91–E93 and E96 now certify inverse series,
logarithmic hypergeometric reduction, gamma reflection and the trilogarithm
at one half. All eight limits E34–E41 now have certificates from local series,
positive-tail asymptotics or a real bound. E44–E49 now certify periodic
solutions, a real Lambert inverse, all symmetric tuples and strict intervals.
E42 now lifts all six complex roots of the squarefree eliminant through
the original graph equation. E43 certifies the five radical branches of a
solvable quintic trinomial. E97 certifies the open cubic stability region
from its characteristic polynomial. E98–E103 certify the Lyapunov and Riccati matrices, global Lie rank,
center-manifold coefficients, and two polynomial nonnegativity claims.
All six E number-theory cases and all five E linear-algebra cases now pass
with certificates. E77–E81 cover the symbolic spectrum, Jordan blocks, a
planar matrix exponential, a factored determinant and Smith invariant factors.
E54 and E59 now check Sylvester determinants, including minimality of the
sum of independent square roots in E59. E55 checks both component degrees
and exact polynomial composition.
D6 certifies unilateral Z-transforms of polynomial sequences on the full convergence region. D11 checks the submitted Taylor polynomial, the requested degree and the remainder order.
All nine E indefinite integrals now pass with certificates. E4 uses exact residues at the complex roots of a squarefree denominator. E2 checks a logarithmic derivative on a quartic curve using its constant norm. E8 checks a primitive of a polynomial Bessel moment by comparing every Taylor coefficient after differentiation.
E53 counts 26 distinct projective torus points with a weighted trace form. Each has six lifts to the original cyclic system. All 114 executable E cases now pass with a certificate.
For G, sparse division orders live terms in a heap and caches their first applicable divisor. The product and chain criteria discharge redundant critical pairs. When a rational solve exhausts its term budget, a bounded prime-field run suggests which pairs to lift. The rational checker verifies all required critical pairs and both ideal inclusions. Remaining systems need simultaneous sparse linear reductions and reconstruction of large rational coefficients. All 14 I cases now pass with certificates. I5 differentiates the expanded sum on its real differentiability domain, including the zero-base branches. I6 checks the exact Taylor coefficients. I10–I12 certify pointwise numerical errors and I13–I14 certify the native program and all scheduled calls. J1 now certifies a complete 32-root representation, with 16 real roots.
J2 now certifies all 70 complex solutions of the cyclic system, with 10 real lifts, using a separating linear form. J3 now certifies all 32 complex solutions and eight real lifts of eco7. J4 certifies all 233 complex solutions and 11 real lifts by decomposing the symmetric cubic system into 41 coordinate partitions. The pinned numerical grader stops at degree 96.

The input inventory translates all 639 F and 641 H integrands. The upstream
MathJSON adapter handles 614 F inputs and all H inputs. The local extension
covers the remaining 25 F inputs with their original diagnostics.
96 F and 505 H inputs contain a parameter in an exponent. Prioritize explicit
power domains and exceptional exponents, then guarded substitutions in affine
powers. Trigonometric functions occur in 248 F and 204 H inputs. Radicals or
explicit fractional powers occur in 262 F and 57 H inputs. These overlapping
feature counts prioritize work; certified workload gains are measured in the
[scoreboard](benchmarks/SCOREBOARD.md). Regenerate counts with
`node benchmarks/integration-inventory.mjs` in the benchmark environment.

The logarithmic-phase comparison includes eight H entries with a
power weight: H9, H12, H13, H236–H238 and H316–H317. Use the original
uncancelled power and distinguish its base from the power inside the
logarithm. For a weight $(ex)^m$, check the exceptional value $m=-1$ and the
resonant exponential cases separately. The checker differentiates the original weight along positive dilations on
each half-line. At an admitted origin, the logarithmic phase is constant
and the certificate checks the difference quotient on each admitted side.
A restricted proof contributes to the
unrestricted score only if its cases cover the original domain.

## Reachable coverage at the pinned workload

<!-- coverage tiers -->

The kernel has **1,274 certified passes on 1,519 mathematical workloads**. The [case inventory](benchmarks/results/coverage-ceiling.tsv) contains 0 unsupported integrals, 7 unsupported Gröbner systems and 1 workload underdetermined by statement. Each row gives the structural class, regular-domain elementarity evidence, literal reference capabilities, estimated effort and grading eligibility.

| Estimated work per shared method | Unsupported cases | Eligible for a benchmark pass |
| --- | ---: | ---: |
| Existing method, roughly 1–3 engineering days | 0 | 0 |
| New reduction and checker, roughly 1–2 weeks | 0 | 0 |
| Algorithm or certificate research, open-ended | 7 | 7 |

The original milestones were 1,217 and 1,260. The short and intermediate cohorts are complete. The remaining unsupported systems require research.

The frozen grader admits at most **1,281** passes, leaving a gap of **7**. F/H have 189 inputs with fewer than four real source stencils and 47 explicit exclusions. D2 has an infinite solution set and J4 exceeds the degree limit. F349 already belongs to the 189 and keeps its recorded wrong verdict. Mathematical receipts can still cover these cases. [Extra diagnostic points](benchmarks/README.md#suggested-diagnostic-points-for-unverified-results)

G15 and G29 retain the 2,048-bit budget.

<!-- end coverage tiers -->

The release-candidate sweep closed Eco10 in both declared fields (G21 and G22). The eleven open G systems have measured per-method limits, including explicit positive-dimensional families for Cyclic8 and Cyclic9 and separating rational projections for Eco11 and Eco12. [Per-system research notes](benchmarks/README.md#release-candidate-g-research-notes)

### Post-ceiling decisions

On 2026-12-03 the maintainer classified F608 as **underdetermined by statement**. For a fixed f, its double primitives differ by C₁x+C₂. With f=0, a=0 and b=1, choosing 0 or x+1 changes the integrand at x=0 from 0 to 1. The frozen workload retains its original statement and its own reporting category. [F608 research note](benchmarks/README.md#f608)

The original intermediate cohort reached 1,259. F639 subsequently raised the total to 1,260. F9 then raised the total to 1,261, passing on six real stencils and both directions of the complex stencil. Its elementary reduction leaves the logarithmic integral. After the substitution `t = log(x)`, the logarithmic remainder requires a rational solution of `R′ + R = 1/t` for an elementary primitive. Pole orders at zero exclude that solution. On 2026-12-03 the maintainer explicitly reopened F9, superseding the earlier hold in `6186a5c`.

| Post-ceiling track | Pinned evidence |
| --- | --- |
| Missing result representations | The reference forms use elliptic E (F67), elliptic F (F400), generalized hypergeometric pFq (F614), higher or unspecified polygamma (F629), and RootSum (F639). F639 now passes with a finite logarithmic root sum. Derivative rules and interval evaluators now cover the other named functions on regular charts. F67, F400 and F614 now have derivative and non-elementarity certificates on explicit domains. The pinned source has zero usable real stencils for all three. F629 now uses pole subtraction and a shifted series with an interval tail bound on every regular real component for b≠0, including negative a. The pinned reference excludes it. [Definitions and domains](docs/special-functions.md) [Case inventory](benchmarks/results/coverage-ceiling.tsv) |
| Interface benchmarks | A_ffi measures five native dispatch workloads. A_interfaces contains sixteen workloads, eight applicable to the current runner. They have their own scoreboard and budgets. [Interface results](benchmarks/SCOREBOARD.md) |
| Browser integration | The local ESM and dedicated Worker entry points return domain-bound traces or structured errors. Each request runs with its own deadline and allocation budget. The integration note records the supported MathJSON operations, bundle size and measured startup on both paths. CAScad owns the notebook integration. [Consumer API](docs/cascad-integration.md) |
| Gröbner membership replay | G15 reached at least 28,907 coefficient bits and 475.9 seconds before timing out. G29 completed the unrestricted diagnostic at 7,479 bits in 381.0 seconds. The maintainer retained the 2,048-bit limit. G15 now closes reverse inclusion by a localized dimension bound. G29 now passes by exact rational change of order and quotient-coordinate verification. [Exact replay measurements](benchmarks/README.md#cost-of-rational-ideal-membership) |

A structural scan of all 1,279 array-form F/H inputs matched F67, F400 and F614; the remaining scalar input cannot contain either shape. These methods yield three additional mathematical receipts and zero additional numerical passes. For F629, shifting the pole series now continues the primitive beyond its first disk.

After F9, the remaining 20 gradeable workloads consist of five integrals and fifteen Gröbner systems. For integrals with too few real source stencils, the supplemental probe table records what can be checked on the certified domain. [Diagnostic probes](benchmarks/README.md#suggested-diagnostic-points-for-unverified-results)

## Teaching, local proposals and recheckable documents

1. **Context and case splits.** Start from a typed request with declared domains, units where relevant and the premises sent to each backend. For a sign-dependent answer such as a real square root, offer the missing assumption or disjoint exhaustive cases. Check branch coverage and print each result's validity domain.
2. **Learner submissions.** Accept the student's next move in algebra, calculus and equation solving. Return the first failed obligation and a rational witness when available. Generate exercise variants by substituting parameters and rechecking guards. Grade only verified claims. Offer accessible MathML, spoken math and braille descriptions in consumers.
3. **Local natural-language proposals.** A user-selected model running on-device (WebGPU where available) can translate the question into an editable request, choose a method or draft a keyed explanation. Show the interpreted goal, units and assumptions for confirmation. Route the resulting proposal through the same checker. Test mistranscribed bounds, invented hypotheses and plausible wrong answers offline.
4. **Multiple backends.** Extend the comparison runner into an offline router for the native kernel, Compute Engine, giac-wasm and SymPy via Pyodide. Record the actual inputs, versions, budget, raw outputs and guards for every attempted engine. Replay certificates independently. Cross-engine agreement is an observation.
5. **Document replay.** Give notebook consumers an API to replay archived bytes, detect changed versions or claims and expose a per-result status on reopen and export (LaTeX, PDF, slides, interactive pages). Local-first collaboration belongs in consumers. Rule packs can add independently audited certificates. Certified plots require interval enclosures, including pole isolation.

## Baseline and first milestone

At `8efd7ea`, the [integer prototype](prototypes/integer-factorization/README.md) factors all 13 fixed test integers and checks their prime factors with recursive Lucas certificates. Compute Engine 0.169.2 and 0.194.3 completed nine in our local comparison. The [polynomial prototype](prototypes/polynomial-factorization/README.md) has 20 passing tests covering explicit parents, rational coefficients, small prime fields and quadratic extensions. Compute Engine currently proposes the rational polynomial factors. The [three-mode comparison](benchmarks/SCOREBOARD.md) now certifies all 13 integer and eight polynomial factorization workloads in the native kernel. On the same inputs and wall budgets Compute Engine supplies nine and seven complete results respectively. Other families are measured independently.

| First deliverable | Acceptance test |
| --- | --- |
| One runner for Compute Engine alone, our kernel alone and our kernel with fallback | Replay the same requests on the same machine. Record versions, actual inputs, budgets, backend and checker outcomes. Attribute every delegated answer. |
| A public `factor` entry point for integers and polynomials | Repeat 13/13 complete integer factorizations through the API. Reconstruct every product and verify primality, including on fresh inputs with different factors. |
| Sparse multivariate polynomials with an explicit monomial order | Factor $x^6-y^6$ over the rationals into two linear and two irreducible quadratic factors. Verify all eight polynomial benchmark cases and repeat on expanded, renamed and independently generated inputs. |

## OpenSymbolicRules throughout the engine

Use [OpenSymbolicRules (OSR)](https://opensymbolicrules.github.io/) for symbolic transformations. Pin each catalog, verification report and conformance suite together. Pin the base URI and digest of every OpenMath content dictionary used in a trace. Check applications in the domain named by the rule. A certificate for a real identity cannot justify a complex rewrite across a branch cut.

1. The [offline conformance runner](conformance/README.md) matches all 6,038 cases at the pinned revision, comparing the expression, ordered rule IDs and normal-form flag. Maintain the published matching strategy, rule priority, binding and step budget. Replay the [language-neutral suites](https://github.com/OpenSymbolicRules/Conformance/tree/70349ef/suites) for algebra, trigonometry, logic and calculus, followed by integration. Compare the resulting expression, ordered rule IDs and normal-form flag.
2. For each application, record the rule ID, domain-specific status, report digest, guards and the premises that discharged them. A numerical finding remains evidence. An unresolved guard stays open. Exact algorithms such as integer factorization produce their own certificates.
3. For Laplace, Fourier, distributions and special functions, inventory applicable rules in the pinned catalogs first. Where a rule is missing, draft its domain, convention, guards, positive examples and rejection cases locally. Propose it to the relevant OSR owner. Promote it to a certified rule only when the published verification supports that claim. Follow the [OSR verification pipeline](https://github.com/OpenSymbolicRules/opensymbolicrules.github.io/blob/11fd248/content/pipeline.md).

Every teaching trace opens with the declared context and what the backend actually received. Bind each assessment to its input, output, relation and premises. Preserve the raw proposal and engine version. Target the agreed `step-trace` format for `proven`, `refuted` and `unchecked`, with the premises used and obligations remaining. For example, simplifying $\sqrt{x^2}$ to $x$ uses $x\geq0$ in the real domain.

## Guided integration for teaching

The [guided integration prototype](prototypes/guided-integration/README.md) runs two real primitive studies in a local browser worksheet or terminal. The learner can request graded hints, submit a method, correct a refuted step and check an independently obtained answer. The substitution exercise reduces a trigonometric integral to a rational one. The by-parts exercise exposes the residual integral. The [full learner API design](docs/guided-integration.md) includes definite and improper integrals.

| Work item | Acceptance criterion |
| --- | --- |
| Recognize and propose one move (first implementation available) | Compile guard-aware patterns once, return named bindings and preserve priority. Use ordered syntax for conformance profiles and opt into associative or commutative matching only for operators whose domain supports it. A proposed rewrite records its location. A budget-exhausted search is distinguishable from no match. |
| Scale matching for larger catalogs | Share deeper discrimination tests across rules. Add optional slots with defaults, bounded sequence captures and associations of multiple operands where a profile permits them. Cross-check optimized matches against an exhaustive reference on small expressions. Measure candidate counts, visited states and time on representative catalogs. |
| Load rules offline with an audit | Report each skipped rule and unsupported operator or guard. Load errata only when the original rule digest matches. Expose the catalog revision, actual method, backend and remaining conditions per step. |
| Route methods transparently | A learner can require a particular method. In automatic mode, try rational reduction on rational inputs and eligible guarded rules on other inputs. Compare both orders with identical budgets and record which succeeded. Derivative recognition and product-rule hints precede answer disclosure. |
| Introduce parameter cases and improper endpoints | For a missing sign, offer an assumption or exhaustive branches. Test $\int_1^\infty x^{-a}\,dx$ for $a>1$, $a=1$ and $a<1$, including independent one-sided limit checks. |
| Reuse algebra across subjects | Use the same partial-fraction operation in a rational primitive and in inverse Laplace evaluation. Carry support, delays and the region of convergence into the transform assessment. |

## Differential calculus

The [differentiation API and polar-coordinate exercise](docs/differentiation.md) cover smooth real maps, including rectangular Jacobians, scalar gradients and Hessians. Learners can submit one entry or a whole matrix. The coordinate order and output order are part of the problem.

| Work item | Acceptance criterion |
| --- | --- |
| Derivative rules and guided proofs | `partialSteps` traces linearity, product, quotient and chain rules on the original expression within the globally smooth real fragment. `checkPartialSteps` checks submitted local results and locates the first failed or unresolved prerequisite. Replay eligible OSR calculus rules independently with bound variables, domains and discharged guards. |
| Differentials and composition | `directionalDerivative` computes $Df(a)v$ for safe-integer points and directions, including rectangular maps. Extend to exact rational inputs and verify $J_{g\circ f}(a)=J_g(f(a))J_f(a)$ with rectangular test maps. Cover swapped coordinate order and a singular derivative. |
| Higher and implicit derivatives | Check second-order chain rules and mixed partials under stated smoothness. For an implicit function, expose the invertibility condition on the dependent-variable block. Exercise $x^2+y^2=1$ on each branch where $y$ is nonzero. |
| Changes of variables in integrals | Distinguish the signed determinant from its absolute value in a volume element. Verify polar coordinates on an injective chart and check singularities, bounds and orientation before transforming the integral. |
| Domains and scale | Handle derivatives on open subsets, piecewise junctions and branch-sensitive functions. Benchmark shared subexpressions and sparse Jacobians with exact entry checks. |

## Differential equations

Every solution proposal carries its declared domain, dependent variables, regularity and the exact input, settings and raw answer of each backend. Check the residual by substitution on the domain, then check each initial and boundary condition separately. Bind assessments to the original problem in step-trace. A family that satisfies the equation can still have open completeness, dimension, existence or uniqueness obligations. A theorem such as Picard–Lindelöf requires its continuity and local Lipschitz hypotheses. Distinguish local uniqueness from continuation to the requested interval.

| Priority and coverage | Work item and acceptance criterion |
| --- | --- |
| First ODE slice, D8; then E70 | The first-order solver checks a polynomial real coefficient on the whole real line. D8 checks the residual, datum and uniqueness for $y'=-2y$, $y(0)=1$. Extend this to inhomogeneous equations on declared intervals. Refute a candidate with the correct residual and wrong initial value. |
| E63–E74, twelve ODE cases in E plus D8 | Solve first-order linear and separable equations, preserving equilibria lost by division. E74 now checks all three Jordan-block residuals and initial data. Extend constant-coefficient methods to forcing by undetermined coefficients or variation of parameters. Exercise complex and repeated roots, resonance, independence of the homogeneous basis and both initial conditions. Check Euler–Cauchy on each interval avoiding the singularity. |
| Extend first-order and system methods | Test exact equations and integrating factors on their domains, Bernoulli and homogeneous substitutions, and Riccati with a supplied particular solution. For $x'=Ax+b(t)$ verify a fundamental matrix, its determinant and the forcing term. Test diagonalizable and Jordan matrices. For boundary data distinguish no solution, a unique solution and a family. |
| D4–D5 and E88–E90 provide transform prerequisites | Solve a forced linear ODE by Laplace transform and check its time-domain residual and data. For delayed impulses also verify support, jump conditions and the distributional residual. |
| Series and special functions | At an ordinary point, verify a recurrence and all coefficients through a stated residual order. At a regular singular point verify the indicial equation, including repeated roots and logarithmic branches. Use Airy, Bessel and hypergeometric examples. Record a convergence radius or lower bound with its own proof status. |
| E75 transport and E76 heat first, then supplemental PDE problems | Classify second-order PDEs from the principal symbol, including a type change. Solve linear and quasilinear transport along characteristics on the domain where their map is invertible. For heat, wave, Laplace and Poisson on standard domains use separation, Fourier series and transform methods. Verify a d’Alembert wave against both initial data. Check the PDE residual, boundary traces, orthogonality, convergence (including permission to differentiate the series), regularity and well-posedness separately. |
| Supplemental DAE problems | Treat semi-explicit and fully implicit systems $F(t,x,x')=0$. Record a Pantelides-style structural reduction and check every differentiation, hidden constraint and consistent initial datum. Prove the differentiation index separately from a structural estimate. For a linear pencil verify regularity and a Weierstrass decomposition, or Kronecker blocks for a singular pencil. Check equivalence in both directions on consistent trajectories. Include incompatible initial data and a reduction that introduces spurious solutions. |

The [scoreboard](benchmarks/SCOREBOARD.md) counts D8 and E63–E74 as ODE solves and E75–E76 as PDE solves. The pin has no DAE solve workload. E68 certifies the real Bernoulli branches, including the equilibrium. E75 certifies the arbitrary-profile characteristic solution. E76 checks the heat residual and all three data for a finite sine expansion. A supplemental wave IVP now produces d’Alembert’s formula for polynomial displacement and velocity on the whole line at a rational initial time. Its checker verifies both initial traces, the PDE residual and classical uniqueness. For real two-variable equations with polynomial principal coefficients, the checker now classifies the symbol point by point. Tests include a change of type across the Tricomi line and distinguish a rank-one symbol from a vanishing second-order part. Supplemental rectangular Poisson and Laplace boundary-value problems now check the polynomial solution, all four Dirichlet traces, and classical uniqueness by the maximum principle. The four Brusselator Jacobian cases (E104–E107) exercise sparse differentiation and exact traces of the resulting matrices. Supplemental cases measure coverage outside the pinned denominator. The first linear DAE IVPs check regular two-state descriptor pencils of differentiation index two with polynomial forcing. Tests exercise consistent data, inconsistent hidden data and a spurious trajectory introduced by dropping the original algebraic constraint. Purely nilpotent regular descriptor blocks of up to six states now have exact index and consistency checks. The index-three exercise compares each original row and each initial component.

## Development milestones

| Milestone | Implementation | Evidence to close the milestone |
| --- | --- | --- |
| Exact algebra | Polynomial division, GCD, square-free decomposition, modular factorization and lifting over the integers and rationals. Extend finite-field arithmetic beyond the current small-prime limit. | Check quotient and remainder identities, multiplicities and irreducibility in the declared ring. Include positive characteristic, repeated roots and nonmonic inputs. |
| Calculus | Symbolic derivatives, rational integration by partial fractions, substitutions, guarded integration by parts, limits and truncated power series. Use OSR for eligible transformations. | Differentiate a proposed primitive on each stated interval. Keep poles and branch obligations. Derive the order-15 Taylor expansion of $\sin(\cos(1+x))$ and check its coefficients. |
| Equations and linear algebra | Real root isolation, rational inequalities, periodic solution sets, exact matrix elimination and linear systems. Use these for constant-coefficient initial-value problems. | Check residuals and completeness separately. Return all $k\pi$ for $\sin x=0$ over the reals. Check both the differential equation and the initial conditions for an ODE solution. |
| Transforms and generalized functions | Introduce classical Laplace and Fourier transforms first. Add distributional results once test-function spaces and distributional derivatives are available. | Pass the convention-sensitive examples below in both directions, including rejection cases. |
| Special functions | Start with Gamma, Beta, erf and erfc. Add Bessel functions, Airy functions and hypergeometric functions as integrations, transforms and ODEs require them. | Verify special values, recurrences and defining differential equations under their conditions. Exercise poles, cuts and exceptional parameters. |
| Advanced algebra and scale | Gröbner bases over rationals and larger prime fields, elimination and rational univariate representations. Profile sparse expansion, differentiation, substitution, evaluation and code generation on large inputs. | Check ideal membership in both directions and reduce S-polynomials. For lifted solutions, check substitution, denominator conditions and completeness. Report peak memory and timeout boundaries. |

## Analytic conventions and first acceptance cases

| Area | Contract and first executable cases |
| --- | --- |
| **Laplace and inverse Laplace** | Carry the time and frequency variables, unilateral or bilateral convention, support and region of convergence. For the unilateral transform, verify $t e^{-2t}\mapsto 1/(s+2)^2$ for $\mathrm{Re}(s)>-2$. For the bilateral inverse of $1/(s+2)$, distinguish the right-sided and left-sided answers using the convergence region. Leave the inverse ambiguous when that region is missing. Specify treatment of impulses at the origin before using derivative rules for initial-value problems. |
| **Fourier and inverse Fourier** | Start with angular frequency, forward kernel $e^{-i\omega t}$ and inverse factor $1/(2\pi)$. For real $a>0$, verify the transform of $e^{-at^2}$ is $\sqrt{\pi/a}\,e^{-\omega^2/(4a)}$. Test inversion, shifts, scaling and convolution, including sign and normalization. Record whether an integral converges classically or the result is distributional. |
| **Distributions** | Represent the Dirac delta, its derivatives, the Heaviside distribution and principal value. Define equality by action on the specified test-function space. Use tempered distributions for Fourier transforms. Verify $H'=\delta$, $\langle\delta',\varphi\rangle=-\varphi'(0)$, and $\mathcal F[1]=2\pi\delta$ with the convention above. Support multiplication by smooth functions. Leave $\delta^2$ undefined in the standard theory. Finite samples of test functions are regression checks. [Distribution reference](https://dlmf.nist.gov/1.16) |
| **Special functions** | Give each function its parameter domains, singularities and branch convention. Check $\Gamma(1/2)=\sqrt\pi$, $\Gamma(5/2)=3\sqrt\pi/4$ and the Gamma recurrence where both sides are finite. For a Bessel solution, check the ODE plus its normalization. Compare high-precision values away from singularities and on each side of a selected cut as a separate numerical test. [Gamma identities](https://dlmf.nist.gov/5.5) |

A first application joining these milestones is a forced linear ODE with causal support. Solve it by Laplace transformation, invert it and recover the initial data. Then replace the forcing by a delayed impulse. The distributional residual and the jump at the impulse must agree with the original equation.

## Measuring progress

Target every pinned family from A through J. The [running scoreboard](benchmarks/SCOREBOARD.md) separates certified, solved but unchecked, wrong, unsupported, no answer and unmeasured workloads for each backend mode. Use the benchmark definitions pinned at `128388b28fb59e8f6669bf308efd1071d92e310a` and keep the raw per-case results. Start with factorization (B/C), integration (F/H) and scale (I). Use coverage and the general problem suite (D/E) to select later features. Add independent analytic cases for topics the public suites cover sparsely.

- Record the benchmark verdict, mathematical assessment, elapsed time and peak memory separately. Measure cold and warm runs, Node.js and Chromium, and compare speed on cases both engines solve.
- Preserve the published Compute Engine reference for F, H and I. On the measured run it passed numerical checks on 25/639, 8/641 and 12/14 cases respectively. Re-run both engines under identical limits before claiming improvement. Report newly solved, lost, wrong and unchecked cases by family.
- Prioritize the largest unsupported F/H classes in the scoreboard. For binomial products with arbitrary orders, certify the full Euler moment across zero offsets and resonances. Record each restricted proof with its own premises and candidate.
- Keep an integration holdout independent of the rules used for development. H is drawn from OSR, and F shares some upstream integration material. Passing conformance, improving on H and generalizing to unseen integrals answer different questions.
- For the first comparative release, target 13/13 on integer factorization, 8/8 on polynomial factorization, a net gain on held-out integration with no increase in wrong answers, and retention of the 12 verified scale cases. Publish supplementary transform and distribution results alongside their precise conventions.

### Final Gröbner disposition after v0.2.0

The bounded G work closed on 2026-12-03. The kernel certifies the required basis on 30 of 37 systems. Each of the seven other systems has a final research note with the scope of its partial results and the remaining mathematical obligation. G35 has a rational CRT projector and exact intersection generators. G36 has a rational change of order through degree four. G37 reached 71 new pivots from its 637-row checkpoint. [Seven final dispositions and reproduction commands](benchmarks/README.md#final-disposition-of-the-seven-gröbner-systems)

Across the 1,519 mathematical cases the kernel has 1,274 certified passes, 236 domain certificates without a benchmark verdict, and one certified result with a branch disagreement (F349). F608 remains underdetermined. The post-release work adds partial algebraic certificates and diagnostics. The recommended user release remains v0.2.0, which provides the current browser/Worker API and full-case coverage. [Scoreboard](benchmarks/SCOREBOARD.md) · [Coverage inventory](benchmarks/results/coverage-ceiling.tsv)
