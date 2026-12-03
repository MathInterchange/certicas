# Certicas

Certicas is a computer algebra system in TypeScript. Each answer comes with a checked step trace whose verdict is proven, refuted or unchecked.

The [browser module and Worker](docs/cascad-integration.md) expose `evaluate(request)` and return a MathJSON result with its checked step trace.

The [TypeScript integer factorization prototype](prototypes/integer-factorization/) runs in Node.js and in a browser. It uses BigInt arithmetic on the CPU and can use WebGPU to score candidates in the quadratic sieve.

The prototype is independent of the OpenSymbolicRules rule catalog. Its tests verify the factors of 13 test integers using exact multiplication and primality certificates. These checks carry no OSR rule proof status.

[Run the CPU and WebGPU benchmarks on your machine](prototypes/integer-factorization/TESTING.md)

The [exact polynomial ring experiment](prototypes/polynomial-factorization/) defines coefficient domains, polynomial rings and their generators in TypeScript. It compares checked factorizations of the same polynomial over the rationals and over finite prime fields.

The [guided integration worksheet](prototypes/guided-integration/README.md) lets a learner choose a substitution or integration by parts, see an exact counterexample and check a final primitive independently.

The [differentiation API and Jacobian exercise](docs/differentiation.md) cover ordinary and partial derivatives, gradients, Hessians and signed Jacobian determinants in ordered real coordinates.

The [acceptance scoreboard](benchmarks/SCOREBOARD.md) compares the kernel, Compute Engine and the kernel with fallback. Use the [replay instructions](benchmarks/README.md) to check the stored integer certificates offline. The single TypeScript entry point `factor` accepts a positive bigint or a polynomial with its coefficient field.

```js
import { factor, GF, polynomialRing } from "./cas/factor.ts";
const integer = await factor(360n);
const [, x] = polynomialRing(GF(5), "x");
const polynomial = await factor(x.pow(2).add(1));
console.log(integer.trace.summary.status, polynomial.trace.summary.status);
```

The [symbolic integration entry point](cas/integrate.ts) proposes a primitive in one real variable and checks its derivative on the declared domain. Its benchmark includes a separate finite-difference verdict. The [OSR conformance runner](conformance/README.md) checks the pinned rule semantics offline.

For real antiderivatives, `integrate(["Divide", 1, "x"])` returns
`["Ln", ["Abs", "x"]]`. Its receipt excludes zero and lists two open
intervals. The full family adds an arbitrary constant on each interval.
Submitting `["Ln", "x"]` through `primitiveResult` gives an exact
definedness counterexample at −1.

The rational integrator performs polynomial division and partial fractions
over rational linear factors, with repeated poles and removable holes
retained in the domain. For a linear numerator over a quadratic denominator
with two irrational real roots, it also computes the residues in the real
quadratic field. Each interval in the certificate has its own constant.

Declare free real coefficients when integrating a polynomial. For example,
`integrate(["Multiply","a",["Add","b",["Multiply","c","x"]]], {parameters:["a","b","c"]})`
integrates in $x$ and certifies the derivative for all real $a,b,c$, including
zero. The certificate compares the sparse coefficients exactly. A changed
coefficient yields a rational assignment where the derivative is wrong.

For an affine base with real exponent $m$, the integrator separates zero
slope and $m=-1$ before dividing. To study $(a+bx)^m$ on the positive-base
interval, pass `{parameters:["a","b","m"], positiveBase:base}` with the same
MathJSON `base` as in the input. The bound certificate checks each branch
by differentiation. Omitting the premise leaves a named obligation for the
nonpositive base.

For an exponent known to be integral, pass
`{parameters:["a","b"], integerParameters:["m"]}`. The kernel records
$m\in\mathbb Z$ in OpenMath and checks the power rule on the entire natural
real domain, including negative bases. Nonnegative integer powers are
polynomials. Negative integer powers exclude zeros of the base, with an
independent integration constant on each connected component.


To normalize a primitive at an interior point, pass `componentAnchor` to
`integrate`. For example, this request studies a power-weighted cosine on a regular real interval containing zero.

```js
import { integrate } from "./cas/integrate.ts";
const weight = ["Power", ["Add", 3, "x"], "m"];
const wave = ["Power", ["Add", 4, ["Sin", "x"]], "n"];
const result = await integrate(["Multiply", ["Multiply", weight, ["Cos", "x"]], wave], {
  parameters: ["m", "n"], componentAnchor: 0
});
console.log(result.trace.context.premises, result.trace.summary.status);
```

The trace states where the primitive is valid. For the binomial products it joins the Euler moments through admitted zeros. For the wave series it gives the segment conditions for convergence.

For a polynomial times a geometric sequence, pass exact coefficients in
ascending degree. This example sums $k^2/2^k$ from one to infinity.

```js
import { sumPolynomialGeometric } from "./cas/factor.ts";
const sum = await sumPolynomialGeometric({
  index: "k", upper: "PositiveInfinity", coefficients: [0, 0, 1], ratio: "1/2"
});
console.log(sum.value, sum.trace.summary.status); // 6, valid
```

The kernel entry point also exposes checked polynomial invariants, partition
counts and quadratic-surd calculations. Integer counts and Pell coordinates
use decimal strings so the JSON results remain exact.

```js
import { partitions, polynomialInvariant, solveSurd } from "./cas/factor.ts";

const det = await polynomialInvariant({
  kind: "Determinant", parameters: ["a"], matrix: [["a", 1], [1, "a"]],
});
const count = await partitions(200);
const pell = await solveSurd({ operation: "pell_solution", radicand: 61 });

console.log(det.trace.summary.status); // valid
console.log(count.value); // "3972999029388"
console.log(pell.value); // { x: "1766319049", y: "226153980" }
```

### Checking a submitted result

`checkedRequest(source)` selects an implemented study from its mathematical
request, domains and premises. Its `value` is a proposal. Use `assess(candidate)`
to check an independently supplied answer to that same problem. An unsupported
request returns `undefined`. For example, the cosine integral below is absolutely
convergent at both ends.

```js
import { checkedRequest } from "./cas/factor.ts";

const study = checkedRequest({
  command: [
    "Integrate",
    ["Multiply", ["Exp", ["Negate", ["Power", "x", 2]]], ["Cos", ["Multiply", 2, "x"]]],
    ["Tuple", "x", "NegativeInfinity", "PositiveInfinity"],
  ],
});
study.assess(["Divide", ["Sqrt", "Pi"], "ExponentialE"]).status; // "proven"
```
