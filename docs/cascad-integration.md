# Calling the checked kernel from CAScad

Ship the contents of `dist/` together, including the third-party license notices. The ES2022 module and dedicated Worker run offline, and each request executes in a fresh, memory-limited QuickJS WebAssembly runtime in its own Worker. The kernel computes its SHA-256 claim bindings inside that runtime. Browser hosts need support for module Workers, nested Workers and WebAssembly. A Content Security Policy must permit local workers and WebAssembly compilation.

```js
import { evaluate } from "./dist/index.js";

const request = {
  context: { domains: { x: "R" }, premises: [["NotEqual", "x", 0]], settings: {} },
  operation: "integrate",
  variable: "x",
  relation: "derivative_equals_input",
  input: ["Divide", 1, "x"]
};
const reply = await evaluate(request);
if (reply.error) console.error(reply.error.code, reply.error.message);
else console.log(reply.result, reply.trace.summary);
// result = ["Multiply", ["Divide", 1, 2], ["Ln", ["Power", "x", 2]]]
// trace.summary.status === "valid"; trace.summary.used is ["p1"].
```

MathJSON input and output are JSON data. Safe integer literals and exact quotients represent numbers. Integer factorization additionally accepts decimal integer objects such as `{num:"360"}`. The context requires named domains, an ordered array of MathJSON premises and a settings object. This version accepts default settings. R denotes real variables and Z denotes integer parameters in integration. The position of a supplied premise assigns its trace ID (`p1`, `p2`, …).

| Operation | Input | Relation |
| --- | --- | --- |
| `compute` | `["Expand",expr]` or `["Simplify",expr]` on supported real expressions. `["FactorInteger",n]` and the Mersenne `["IsPrime",n]` path take closed inputs with `domains:{}`. | `defined_and_equal` |
| `compute` | `["LaplaceTransform",f,t,s]` with `t:"R"`, `s:"C"`, for any combination of `t^j e^{at}` times `cos`, `sin`, `cosh`, `sinh` of `ωt` (ω rational or `√e`) and Dirac terms `["Dirac",k,0]`, plus a few other forms. The result is valid on its half-plane of convergence, stated as a `ConditionalExpression`; some of the earlier forms also accept a premise such as `["GreaterEqual",["Real","s"],0]` that already restricts `s`. | `defined_and_equal` |
| `compute` | `["InverseLaplaceTransform",F,s,t]` with `t:"R"`, `s:"C"`, for every rational function whose denominator splits over ℚ into linear and quadratic factors (any multiplicity, degree ≤ 12), plus a few non-rational forms. A polynomial part gives Dirac distributions at 0, written `["Dirac", k, 0]` for δ^(k) as in the provisional OpenSymbolicRules distributions profile, with the lower limit 0⁻. The result is checked by transforming every term back exactly. | `has_unilateral_laplace_transform` |
| `compute` | `["ZTransform",x,n,z]` with `n:"Z"`, `z:"C"`, for sums of Kronecker deltas `["KroneckerDelta",n,k]`, `n^j a^n` and `n^j ρ^n cos(nθ)`, `n^j ρ^n sin(nθ)` with θ a rational multiple of π with a known cosine or `["Arccos",X]`. The result is a `ConditionalExpression` with its region `|z| > R`. | `has_unilateral_z_transform` |
| `compute` | `["InverseZTransform",X,z,n]` with `n:"Z"`, `z:"C"`, for rational `X` with deg N ≤ deg D whose denominator splits over ℚ into linear and quadratic factors with complex roots. The sequence is checked by transforming it back exactly. | `has_unilateral_z_transform` |
| `compute` | `["Series",f,x,0,n]`, Taylor jets of exponential and circular functions of a linear argument, up to order 16. | `taylor_expansion` |
| `compute` | `["PartialFraction",f,"x"]` for simple poles, and `["GroebnerBasis",["List",…],["List",…]]` over ℚ. | `defined_and_equal`, `reduced_groebner_basis_of_ideal` |
| `compute` | `["Solve",equation,x]` on a real variable, and `["Limit",["Function",f,x],point]` on a real variable. | `complete_solution_set`, `defined_and_equal` |
| `differentiate` | A smooth real expression or a supported special function. Supply the real coordinate as `variable`. The trace checks the value against `D(input,variable)`. | `defined_and_equal` |
| `integrate` | An integrand in the real variable `x` with optional declared real or integer parameters. | `derivative_equals_input` |

These operations expose methods that already exist in the kernel, and each covers a limited class of inputs. Outside it the request resolves to an `unsupported` error rather than an unchecked answer. A transform is unilateral. Taylor jets, partial fractions and Groebner bases are checked on C, which also covers a real variable; the trace then records the variable in C. Integer and complex declarations are accepted only where the method checks them, so a limit over an integer variable is refused.

Render the mathematical assessment from the trace. In the example, removing the nonzero premise gives the same candidate and an `unchecked` assessment with the missing condition in `remaining[].description.params.condition`. The adapter matches declared premises by their exact MathJSON. Its receipt records the inputs sent to the proposer. An unsupported request resolves to a structured error. The API types and the public trace format are available separately. [API declarations](../browser/index.d.ts) · [step-trace](https://github.com/MathInterchange/step-trace)

For a notebook, keep one Worker and match responses by ID. Terminating it cancels running work.

```js
const worker = new Worker(new URL("./dist/worker.js", import.meta.url), { type: "module" });
worker.onmessage = ({ data }) => {
  if (data.error) console.error(data.id, data.error.message);
  else console.log(data.id, data.result, data.trace.summary);
};
worker.postMessage({ id: 1, request });
```

## Request budgets and failures

Call `evaluate(request, {timeMs, memoryBytes})`, or send `{id, request, budget:{timeMs, memoryBytes}}` to the notebook Worker. Both forms resolve to either `{result,trace}` or `{error:{code,message}}`. The caller can supply a plain JSON data tree or a serialized request. Use the serialized form for input supplied by an outside document. Executable JavaScript objects such as proxies fall outside the JSON contract.

| Resource | Default and limit | Enforcement |
| --- | --- | --- |
| Elapsed time | 5,000 ms by default, configurable from 1 to 30,000 ms | The supervising thread measures from request preparation, terminates the execution Worker at the deadline and discards late replies. The guest also polls an interrupt handler. |
| Guest heap | 32 MiB by default, configurable up to 64 MiB | QuickJS meters allocations for the calculation and checker. Budgets below 1 MiB report `memory_budget` before launch. The host browser, Worker bootstrap and WebAssembly runtime have additional fixed overhead. |
| Transfers and concurrency | Input up to 64 KiB, at most 8,192 visited nodes and depth 64. Output up to 1 MiB or one eighth of the requested heap, whichever is smaller. | String accounting uses two bytes per JS code unit. Up to four evaluations can run per API instance. |

Failure codes are `invalid_request`, `unsupported`, `kernel_limit`, `time_budget`, `memory_budget`, `busy` and `internal`. A failure carries no partial answer or mathematical assessment. A successful response may still have an `unchecked` assessment when the result depends on an open obligation. [Runtime limits](https://github.com/justjake/quickjs-emscripten#runtime)

## Load measurement

Chromium 159.0.8154.6 on an Intel Pentium Gold 8505 imported the API in **10.6 ms**. The first checked expansion took **224.7 ms** including import and isolation. Starting the notebook Worker through its first checked reply took **232.1 ms**. These are medians from seven fresh Chromium contexts on loopback HTTP with caching disabled. The notebook Worker measurement follows the main-thread measurement. Every run compared the full result and trace. The execution asset is 1,403,880 bytes (461,863 bytes with gzip level 9). The caller and notebook Worker modules add 11,119 and 5,902 bytes respectively.

Rebuild and check with `npm ci && npm run test:browser-api`. To repeat the browser timings, set `CHROMIUM` to an installed Chromium executable and run `node browser/measure.mjs`. [Raw timing samples](../benchmarks/results/browser-load.json)
