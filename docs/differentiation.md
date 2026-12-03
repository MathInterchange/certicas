# Differentiation in ordered real coordinates

A real map declares its independent coordinates in order and gives one expression per output. A partial derivative varies one coordinate and holds all other coordinates and the optional real parameter `C` fixed. For a map from $\mathbb R^n$ to $\mathbb R^m$, the Jacobian has $m$ rows and $n$ columns. Entry $(i,j)$ is the partial derivative of output $i$ with respect to coordinate $j$.

## Try the polar-coordinate exercise

With Node.js 24 or newer, run the following command from the repository root. Append `--demo` to replay the four entries automatically.

```sh
node prototypes/guided-integration/jacobian.mjs
```

For $F(r,\theta)=(r\cos\theta,r\sin\theta)$, work on one output at a time. First hold $\theta$ fixed, then hold $r$ fixed. The result in the declared coordinate order is

$$
J_F=\begin{pmatrix}\cos\theta&-r\sin\theta\\ \sin\theta&r\cos\theta\end{pmatrix},
\qquad \det J_F=r.
$$

The map is smooth for all real $r,\theta$, including $r=0$, where its derivative is singular. The exercise verifies its differential. A change of variables in an integral requires a suitable chart, its domain and the absolute determinant in the volume element.

## Use the API

From `prototypes/guided-integration`, the following example constructs a rectangular Jacobian and checks a learner's answer. Output indices start at zero.

```js
import { realMap } from "./differentiation.ts";
import { parse } from "./notation.ts";

const coordinates = ["x", "y"];
const expr = text => parse(text, coordinates);
const F = realMap(coordinates, ["x*y", "sin(x+y)", "y^2"].map(expr));

F.partial(0, "y");                         // x
F.checkPartial(0, "y", expr("x"));          // proven
F.checkPartial(0, "y", expr("y"));          // refuted at an exact point
F.jacobian();                              // 3 rows, 2 columns
F.checkJacobian([
  ["y", "x"].map(expr),
  ["cos(x+y)", "cos(x+y)"].map(expr),
  ["0", "2*y"].map(expr)
]);                                        // assessment and all six cell checks
```

For a scalar output, `gradient()` returns the coefficients in the declared coordinates with the Euclidean convention. `hessian()[i][j]` differentiates gradient entry $i$ with respect to coordinate $j$. In one coordinate, `partial(0, "x")` is the ordinary derivative. For a square map, `jacobianDeterminant()` returns a signed expression, with cofactor expansion supported through order four. Expressions can be formatted with `print`. The TypeScript build emits these modules for local browser use.

`directionalDerivative(point, direction)` returns $DF(point)\,direction$ in
output order, including for rectangular maps. Both arrays use the declared
coordinate order and currently require safe integers; `C` remains a fixed real
parameter. For example, `F.directionalDerivative([2, 3], [4, 5])` computes the
directional derivatives of the three outputs in the example above.

## Step-by-step derivatives

`partialSteps(0, "x")` returns a tree of rule applications. Each node contains
the original `expression`, the differentiation `variable`, a `rule` key, its
locally simplified `result`, and the prerequisite `children`.

```js
const g = realMap(["x"], [parse("x*sin(x^2)", "x")]);
const steps = g.partialSteps(0, "x");
// steps.rule is "product"; its second child uses "sine-chain",
// whose child uses "power". steps.result equals g.partial(0, "x").
g.checkPartialSteps(0, "x", steps).assessment.status; // "proven"
```

`checkPartialSteps(row, variable, proposal)` checks a submitted tree against
the original expression and coordinate, then checks each local rule using
the submitted prerequisite results. Algebraically equivalent answers are
accepted when the exact identity checker establishes them. It returns an
`assessment` and the zero-based `path` to the first failed or unresolved
step, visiting prerequisites before their parent. A wrong expression, rule,
coordinate or child count is refuted as a structural mismatch. A mathematical
refutation may include an exact counterexample; unsupported expressions and
unresolved identities remain `unchecked`.

In the terminal, run `node prototypes/guided-integration/derivative.mjs
"x*sin(x^2)"` from the repository root. An optional second argument selects the
variable. Steps are printed from the inner expressions to the final result.
Other declared coordinates and `C` are held fixed in partial derivatives.

The trace and local rule checker use built-in calculus rules; they are **not**
an independently replayed OSR certificate. They have the same expression and
whole-real-space domain restrictions as `partial()`. In particular `1/x` is
rejected rather than silently treated as smooth on all reals. Independent OSR
replay and interval-specific derivatives remain future work.

## Checks and coverage

The prototype supports sums, products, quotients with established nonzero denominators, small positive integer powers, sine, cosine, exponential and arctangent. Construction checks smoothness on the entire declared real space before algebraic cancellation. An unsupported original map raises an error. A proposed entry with an unresolved identity or denominator receives `unchecked`. A refutation includes rational coordinates and disjoint exact value enclosures. Matrix assessment retains every entry's verdict and gives priority to a refutation.

The checker differentiates the original component using the built-in calculus rules and compares expressions exactly. Its result depends on those differentiation rules. Replaying independently certified OSR rules and handling restricted domains are [roadmap items](../ROADMAP.md).
