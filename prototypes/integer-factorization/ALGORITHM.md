# Integer factorization algorithm

The prototype uses BigInt and typed arrays. To factor a positive integer, `factorNatural(n)` extracts small factors, detects perfect powers, tries stage 1 of the Montgomery elliptic curve method (8 curves, B1 = 2000), and then tries the self-initializing quadratic sieve (SIQS). Each successful split yields two proper factors whose product is checked against the input. The algorithm processes those factors recursively. It returns the empty product for 1, labels probable primes above the deterministic primality range and reports any unresolved cofactors. The benchmark corpus extends to 60 digits.

## Sieve implementation

The sieve uses modular roots, multiple polynomials per leading coefficient, partial relations paired by remainder, and elimination over GF(2). The prototype recomputes polynomial roots and keeps a single table of partial remainders.

The optional WebGPU backend computes the integer sieve scores. Each polynomial requires one upload and one readback. Division, greatest common divisors, linear algebra and the product check run on the CPU.

## Reproducing a factorization

```sh
node run.mjs 210000000024964400000672351479
node check.mjs
```

The second command factors all 13 corpus inputs on the CPU and verifies their prime factors using recursive Lucas certificates. The factor search runs independently of the certificates and reference outputs. The script also verifies the products and primality certificates for the archived browser results. See the [test instructions](TESTING.md) to rebuild the sources with TypeScript 7.0.2 and automate Chromium with Playwright 1.65.1.

## Original measurements

The following files record individual observations from November 28, 2026.

| Files | What was measured |
| --- | --- |
| `C10.json` through `C13.json` | One fresh Node.js 24.7.0 process per split |
| `suite.jsonl` | All 13 verified factorizations in one Node.js process |
| `browser-cpu.jsonl` | One fresh CPU Web Worker per input in Chromium 159.0.8154.6 |
| `browser-gpu.jsonl` | The default browser configuration returned no WebGPU adapter |
| `browser-software.jsonl` | SwiftShader found both factors of C10 and matched all 32,768 CPU scores for the first polynomial |

Split times include ECM attempts and SIQS. Worker startup and independent primality verification are outside the timed region. Hardware GPU performance was unmeasured in these runs.
