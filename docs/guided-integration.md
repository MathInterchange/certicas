# Guided integration for French preparatory classes

A student should be able to solve an integral one decision at a time, ask for a hint, try a different route and submit a final answer in their own form. This document specifies the target teaching API. The [runnable first implementation](../prototypes/guided-integration/README.md) supports real primitive studies, on-demand hints, checked submissions and independent final assessment. The core techniques below follow the MPSI/MP2I mathematics syllabus. Improper integrals and recurrences extend the progression to second-year exercises. [Official syllabus, mathematics annex](https://cache.media.education.gouv.fr/file/SPE1-MEN-MESRI-4-2-2021/64/8/spe779_annexe_1373648.pdf)

## The moves the student can make

| Student move | Useful cue and example | What the student supplies or checks |
| --- | --- | --- |
| Recognize a primitive and use linearity | A sum, a scalar multiple or a visible chain rule. For $2x/(1+x^2)$ recognize $u'/u$. | Identify the inner function, derivative and missing scalar. Check the logarithm on its declared real domain. |
| Rewrite the integrand | Factor, complete the square, or linearize $\sin^2 x=(1-\cos 2x)/2$. | Propose an exact identity. Preserve excluded points when cancelling a factor. |
| Change variables | For $\int_0^1 2x e^{x^2}\,dx$, set $t=x^2$. | Give the new variable, substitution, differential and, where applicable, both new bounds. Record the direction of the substitution. Return to the original variable for a primitive. |
| Integrate by parts | For $\int x e^x\,dx$, differentiating $x$ simplifies the remaining integral. | Choose $u$ and $v'$, find $u'$ and $v$, then form $uv-\int u'v$. For a definite integral include the boundary term. Repetition can lead to a recurrence. |
| Divide and use partial fractions | For $1/(x^2-1)$ isolate the simple poles at $-1$ and $1$. | Divide first when appropriate, factor the denominator in the chosen field and check the coefficients by recombination. Integrate the simple terms on each interval between poles. |
| Use the interval | Split at a sign change, use parity, periodicity or the substitution $t=a+b-x$. | State why the symmetry applies to this interval and why the integral exists. For $\int_{-1}^{2}|x|\,dx$, split at zero. |
| Truncate and pass to a limit | At a pole or an infinite endpoint, introduce finite bounds. | Identify each side, justify convergence by a primitive, comparison, equivalence of positive functions or another applicable criterion. Record absolute or conditional convergence when claimed. |

A learner may combine these moves. For Wallis integrals, for example, choosing integration by parts leads to a recurrence, whose initial values and range of indices also need checking. A teaching profile can ask specifically for a substitution or integration by parts. The requested method and mathematical correctness are graded separately.

## Proposed learner API

The snippets specify the caller experience. Mathematical arguments below use expression handles from the host application. A UI renders them in LaTeX and preserves their semantic representation. An integral binds its integration variable, including when a substitution introduces a fresh symbol.

```ts
const problem = integration.primitive({
  context, variable: x, integrand: mul(x, exp(x)), interval: realLine
});
const study = integration.start(problem, { profile: "prepa", hints: "on-demand" });
const origin = study.current();

study.methods(origin);      // available techniques and their parameter slots
study.hint(origin, 1);      // a cue about the product
study.hint(origin, 2);      // which factor becomes simpler when differentiated?

const attempt = study.propose(origin, {
  kind: "integration.by_parts",
  params: { u: x, vPrime: exp(x), uPrime: one, v: exp(x) },
  after: sub(mul(x, exp(x)), integral(exp(x), x))
});
const checked = await study.assess(attempt);
const next = study.apply(origin, checked); // only a proven step advances the checked path
const answer = sub(mul(x, exp(x)), exp(x));
const final = await integration.certify(problem, answer);
```

| API operation | Behavior |
| --- | --- |
| `primitive({context, integrand, variable, interval})` | Freeze the original request. For a domain with disconnected components, create an interval subproblem for each component and preserve their coverage in the parent goal. |
| `definite({context, integrand, variable, interval, from, to})` | Preserve oriented bounds and the interval of definition. A proper integral requests an exact value. |
| `improper({context, integrand, variable, interval, from, to, singularities, goal})` | Record finite or infinite endpoints, internal singularities, one-sided approaches and the requested goal (convergence or value). The checker must establish local integrability and account for every singularity. A principal value is a separate problem with an explicit prescription. |
| `methods(state)`, `hint(state, level)` | Return translation keys and parameters. Hint levels progress from a recognition cue, to a choice of method, to the next calculation. The caller chooses when to reveal each hint. |
| `propose(state, {kind, params, after})`, `assess(proposal)` | Accept a student's own transformation, including an alternative method. Return its assessment, used premises, open obligations and any checked witness. Retain an unsuccessful attempt for feedback. |
| `apply(state, assessed)`, `goals(state)` | Check the state and proposal binding, then return a new state with the remaining subgoals. The original state remains available for another route. For example, $\int 2x/(1+x^2)\,dx$ accepts recognition of a logarithmic derivative or the substitution $t=1+x^2$. A student can explore an unchecked attempt on a tentative branch. |
| `certify(problem, candidate)` | Independently assess the original goal, return named obligations and their assessments, even if the student took no hints or submitted an incorrect intermediate step. |

## Two separate assessments

For $\int x e^x\,dx$, the by-parts step leaves $\int e^x\,dx$ as a visible subgoal. Recognizing its primitive gives $(x-1)e^x+C$. The end checker establishes differentiability and $((x-1)e^x)'=xe^x$ on the real line. It accepts $(x-1)e^x+7$ as another representative. If the student proposes $xe^x+e^x$, its derivative at $x=0$ is $2$ and the integrand there is $0$. That rational witness explains the sign error. A later correct answer can pass its final check while the earlier attempt remains refuted.

For $\int_0^1 2xe^{x^2}\,dx$, choosing $t=x^2$ yields $\int_0^1 e^t\,dt=e-1$. The step checker verifies the differential and the images of both endpoints. The final checker can independently use $F(x)=e^{x^2}$, prove $F'=2xe^{x^2}$ on the interval and evaluate $F(1)-F(0)$. A second test should use different transformed bounds, for instance $[0,2]\mapsto[0,4]$, so that forgetting to change the bounds is detectable.

## Problem, proposal and certification

The MathInterchange owner reviewed this design at the maintainer's request. The following is the proposed consumer mapping, pending implementation and compatibility tests.

- **Problem.** Give the immutable problem an ID. Its mathematical content includes the bound variable, integrand, real interval with endpoint inclusion, oriented bounds and limit directions when applicable, original premises, declared domains, settings, goal and relation. Use official OpenMath symbols for the mathematical input. Record each actual engine invocation separately. An engine may have received fewer premises than the problem declares.
- **Single step.** Map a proposed transformation to `Request(operation, input, context, relation)`, `Proposal(request, value, evidence)` and its `Assessment(status, used, remaining, evidence, reason)`. Method choice and hints belong to teaching metadata. A real OSR application also records the catalog, rule ID, report digest, domain and discharge of each guard. For a substitution using the forward chain rule on a compact interval, continuity and a continuously differentiable substitution can suffice even if the substitution is not injective. An inverse substitution needs an appropriate invertible branch. On an improper interval, the first implementation should support monotone differentiable bijections with explicit endpoint limits.
- **Primitive goal.** MathInterchange recommends `derivative_equals_input`: on each requested interval, the proposed $F$ is defined and differentiable and $F'=f$. Record endpoint derivative conventions if applicable and check piecewise junctions. Use `equal_up_to_constant` when comparing two primitives on each connected component. On the real domain $x<0$, $\log x$ fails definedness at $-2$ even though a checker might internally totalize its logarithm. A consumer lacking the derivative relation reports it as unchecked until its verifier supports it.
- **Definite or improper value.** For an improper integral, establish local integrability, split at each interior singularity and treat the one-sided limits separately. An antiderivative-based value check also verifies the primitive, finite limits on each piece and the oriented sum. For integration by parts on truncated intervals, track the boundary term and which limits justify passage to the improper identity. On $[-1,1]$, the ordinary integral of $1/x$ diverges. Its symmetric principal value is zero. This is a required rejection case for an ordinary-value request.
- **Evidence and binding.** Reconstruct the exact claim from the original problem, candidate, relation and premises. Bind each step using the trace format's SHA-256 of the canonical resolved context, receipt ID and complete proposal. Encode every goal-specific parameter inside that binding. Retain the exact statement and artifact digest for proof-backed checks, the checker version and any axiom audit. Preserve original input bytes separately. Test that a receipt for different bounds, a stronger premise or a different candidate cannot be replayed.
- **Public verdicts.** Use `proven`, `refuted` with a checked rational counterexample, or `unchecked` with a reason and remaining obligations. Preserve finer checker outcomes in diagnostics. Agreement between engines and successful samples remain evidence. A proof of divergence answers a convergence question and must keep its own claim and evidence. A proven final candidate and a fully justified student path are independently reportable.

## First implementation tests

1. Complete the integration by parts and substitution studies above. Verify the expressions, learner-selected parameters, oriented bounds, independent final check and counterexample for a wrong sign.
2. Accept two valid methods for the same integral. A hint request, a rejected step or a stale assessment cannot change the mathematics of the current checked state.
3. Recombine a partial-fraction decomposition exactly. Keep $x=\pm1$ excluded for $1/(x^2-1)$ and accept independent constants on its three real components.
4. Reject cancellation of divergent one-sided limits, accept a convergent improper integral with checked endpoint limits (for example $\int_0^{+\infty}(1+x)^{-2}\,dx=1$), and detect a nondifferentiable interior junction in a proposed primitive.
5. Replay the compatible exported claims through an independent checker. Report unsupported relations explicitly. A trace can be certified step by step only when every required relation and guard has been checked.

### Real primitives with algebraic poles

For a proper rational function with a squarefree denominator, the kernel can return `AlgebraicLogSum(["List", ...p], ["List", ...w], x)`. The two lists give rational polynomial coefficients in ascending degree. Writing the polynomials as \(P\) and \(W\), the displayed value is
\[
  \sum_{P(r)=0} \operatorname{Re}\bigl(W(r)\operatorname{Log}(x-r)\bigr).
\]
The sum ranges over every complex root once. For real \(x\), the principal argument takes the value \(\pi\) on the negative real ray. On each real interval without a pole, a real root contributes \(W(r)\log|x-r|\). Each interval has its own integration constant. The checker verifies a Bézout identity for squarefreeness and the residue congruence \(W P' = N\pmod P\) against the original rational function \(N/P\).

When a Sturm count excludes real roots of \(P\), `ComplexLogSum` gives the same real primitive by summing the complex logarithms before projection. Conjugate pairs make their total real for real inputs. The expression also evaluates holomorphically away from the principal logarithm rays \(r+(-\infty,0]\).
