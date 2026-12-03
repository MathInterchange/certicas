# Exact polynomial rings

Construct a coefficient ring or field, then a univariate polynomial ring and its generator. Each scalar and polynomial carries its parent. Factorization uses the coefficient domain of the input. The following example runs with Node.js 24 from this directory after `npm ci`.

```js
import { QQ, GF, polynomialRing, parent, factor } from "./factor.ts";

const [R, t] = polynomialRing(QQ, "t");
const f = t.pow(2).add(1);
const a = factor(f);                 // t² + 1 is irreducible over Q
console.log(a.assessment.factorization); // "complete"
console.log(parent(f) === R);            // true

const [S, u] = polynomialRing(GF(5), "t");
const b = factor(u.pow(2).add(1));   // (t − 2)(t + 2) over F₅
let product = S.constant(b.unit);
for (const { factor: g, multiplicity } of b.factors) {
  product = product.mul(g.pow(multiplicity));
}
console.log(product.equals(u.pow(2).add(1))); // true
```

## Quadratic extensions

Define an extension by an irreducible polynomial over `QQ` or a prime field. The constructor makes the polynomial monic and checks irreducibility before returning the new field and its generator.

```js
import { QQ, GF, quadraticExtension, polynomialRing, factor } from "./factor.ts";

const [, u] = polynomialRing(QQ, "u");
const [K, i] = quadraticExtension(u.pow(2).add(1), "i");
const [, x] = polynomialRing(K, "x");
const result = factor(x.pow(2).add(1));
console.log(result.factors.some(g => g.factor.equals(x.sub(i)))); // true
console.log(i.mul(i).equals(-1));                                 // true

const [, v] = polynomialRing(GF(2), "v");
const [F4, a] = quadraticExtension(v.pow(2).add(v).add(1), "a");
const [, y] = polynomialRing(F4, "y");
const split = factor(y.pow(2).add(y).add(1));
console.log(split.factors.some(g => g.factor.equals(y.add(a)))); // true
```

Elements use exact coordinates in the basis `1, g`. For example, `K.element(["1/2", -3])` represents `1/2 − 3i`. JSON uses a decimal or fraction string for a base-field coefficient and a pair for a nonconstant extension coefficient. The result identifies the base field, generator and defining modulus so coordinates can be interpreted unambiguously.

## Operations and coverage

| Coefficient parent | Scalar and polynomial arithmetic | Factorization |
| --- | --- | --- |
| `ZZ` | Exact integers, exact scalar division | Outside this experiment |
| `QQ` | Exact reduced fractions | Compute Engine 0.169.2 proposes factors. An independent verifier expands the product over ℚ and checks the irreducibility of linear factors, quadratics and some cubics. |
| `GF(p)` | Residues modulo a prime up to 251 | Extracts linear factors with multiplicity by exhaustive root search. A remaining quadratic or cubic with no root is irreducible. Higher-degree remainders have open irreducibility. |
| Quadratic extension of `QQ` | Exact arithmetic in the power basis, including division by conjugation | Factors polynomials through degree two using an exact square test in the field. Higher degrees retain a checked product and open irreducibility. |
| Quadratic extension of `GF(p)` | Exact arithmetic on pairs of residues | Searches all p² elements for linear factors and certifies rootless quadratics and cubics. Cost grows with field size. |

Use `QQ.element("1/2")` to construct a rational and `R.fromCoefficients(["1/2", 0, 1])` for a polynomial in ascending degree. Large integers accept BigInt or decimal strings. Ring elements support `add`, `sub`, `mul`, `pow` and `equals` on polynomials. Recreating a ring with the same base and generator name reuses its parent. Mixing elements from different parents raises an error. The degree limit for this experiment is 64.

## Interpreting results

The result records the ring, variable, engine and assessment. Rational proposals retain the engine’s raw MathJSON and its internal variable name. When the product is verified, the result includes a scalar and factors with their original parents and multiplicities. A nonzero constant is a unit over a field. Zero has no irreducible factorization.

An assessment reports product identity separately from completeness. For example, the verifier proves the product identity for the proposed single factor of `t^4 + t + 1` over ℚ and leaves its irreducibility open. An incorrect rational polynomial identity returns an exact counterexample. The rational verifier treats variable denominators, unsupported expressions and excessive intermediate degrees as unchecked.

## Replay

```sh
npm ci
npm test
npm run factor -- QQ t '[-1,0,0,0,0,0,1]'
npm run factor -- 'GF(5)' t '[1,0,1]'
npm run factor -- '{"base":"QQ","modulus":[1,0,1],"generator":"i"}' x '[1,0,1]'
npm run factor -- '{"base":"GF(2)","modulus":[1,1,1],"generator":"a"}' x '[1,1,1]'
```

The tests exercise parent compatibility, multiplicities, rational scalars, integers beyond JavaScript’s safe range, incorrect and incomplete proposals, and every monic polynomial of degrees one through three over the fields with two, three and four elements. The four-element test independently checks all roots using two-bit arithmetic.
