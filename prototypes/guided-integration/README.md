# Guided integration

Study a real indefinite integral one move at a time. You can choose a substitution, supply the differential, rewrite a rational expression, integrate by parts, ask for a hint or check a final answer directly. The two built-in exercises are $\sin^3(x)/(1+\cos^2(x))$ and $xe^x$. The API also accepts custom integrands in its expression fragment.

## Try the worksheet

From this directory with Node.js 24, run

```sh
npm ci
npm run build
python3 -m http.server 8000 --bind 127.0.0.1
```

Open the [local worksheet](http://localhost:8000/worksheet.html). The build needs TypeScript. All calculations in the built worksheet run in the browser using local modules.

For the terminal version, run `node cli.mjs trig` or `node cli.mjs parts`. Add `--demo` for a worked transcript. The CLI and `npm test` run directly from source with Node.js 24 and have no dependency installation step. Inputs use explicit multiplication, for example `2*atan(t)`. In the trigonometric exercise, try the following moves.

```text
hint 1
substitute cos(x); sin(x); (t^2-1)/(1+t^2)
substitute cos(x); -sin(x); (t^2-1)/(1+t^2)
rewrite 1-2/(1+t^2)
primitive t-2*atan(t)+C
```

The first attempt is refuted at the rational point $x=1$. The expected derivative is in $[-1,-5/6]$ and the proposed derivative in $[5/6,1]$. The second choice advances to the integral in $t$. On completion the study substitutes back and checks the derivative on the original real line. Choosing $t=-\cos x$ also works with the corresponding differential and integrand.

## Use the API

```ts
import { start, exercises } from "./study.ts";
import { parse } from "./notation.ts";

const study = start(exercises.parts);
const state = study.current();
const attempt = study.submit(state, {
  kind: "by_parts", u: "x", vPrime: parse("exp(x)", "x"),
  uPrime: 1, v: parse("exp(x)", "x")
});
if (attempt.assessment.status === "proven") {
  study.submit(attempt.state, { kind: "primitive", value: parse("exp(x)", "x") });
}
const independent = study.certify(parse("(x-1)*exp(x)+C", "x"));
```

`methods()` returns keyed suggestions with captures. `hint(1..3)` returns a translation key, parameters and English fallback. `suggestRewrite()` returns one local rule, its captures, the zero-based operand path and the complete proposed expression. Only a checked submission changes state. Attempts retain named check results in the returned object. A stale state or a state from another study cannot advance the session.

## Pattern matching

`compileRules` builds reusable dispatch tables for operator heads and, on ordered heads, fixed first arguments. Syntactic matching is the default. The teaching rules opt into associative and commutative matching for scalar addition and multiplication. That mode flattens operands, backtracks on assignments, checks repeated captures and admits one remainder capture per such node. A slot binds one operand. Each rule returns its first binding that passes its guard. Rule priority follows declaration order. The search reports exhaustion separately from a completed search with no matches.

`compileRewrites` visits the expression outermost first, left to right, with a shared search budget, and proposes a single change. For example, the tutor can suggest reserving one sine factor at the numerator path and replacing the other pair by $1-\cos^2x$. The identity checker reassesses the whole expression after the change. The bundled rules are local teaching heuristics. OSR conformance replay, optional captures and full associative partitions remain roadmap items.

## Mathematical coverage

The current goal is a globally smooth real primitive in one variable with an optional arbitrary real constant `C`. Inputs support safe integer literals, rational expressions, integer powers from 1 to 12, sine, cosine, exponential and arctangent. The checker differentiates the candidate, verifies denominator conditions on the original expressions before cancellation, then checks polynomial identities by exact cross multiplication. For sine and cosine of the integration variable it uses a rational parametrization of the unit circle. Global smoothness extends the identity across the omitted point. Other function calls can act as formal atoms when their arguments agree structurally.

A proven result is an exact check within this fragment. A refutation carries a rational point and disjoint exact value enclosures. A missing domain argument, unsupported identity or exhausted algebra budget yields `unchecked`. The substitution subgoal currently asks for a smooth primitive on all real $t$. Interval-specific checks, improper integrals and portable proof receipts belong to the [full learner API design](../../docs/guided-integration.md).
