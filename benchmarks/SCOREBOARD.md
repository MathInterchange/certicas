# Acceptance scoreboard

Pinned revision `128388b28fb59e8f6669bf308efd1071d92e310a`. Each column counts distinct workload indices. A_ffi counts five inputs, each with several native interface timings. The mathematical and interface families are reported separately. See [raw comparisons](results/).

A mathematical certificate is a valid checked trace. A benchmark pass is the verdict from the pinned workload. F/H passes with certificates additionally require a bound domain audit covering all usable real stencils and any required complex stencil. A scoped certificate with an outstanding domain check stays in the unchecked-pass column. Certified without verdict counts a valid domain receipt when the grader lacks enough usable points or explicitly excludes the reference. Each family row counts a workload once. F608 is underdetermined by its statement. The raw records preserve each backend’s observed outcome.

## Mathematical workloads

| Mode | Cases with records | Benchmark passes | Mathematical certificates | Passes with certificate | Passes still unchecked | Passes refuted | Certified without verdict | Underdetermined by statement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| compute-engine | 1519 | 125 | 108 | 101 | 21 | 3 | 7 | 1 |
| kernel | 1519 | 1274 | 1511 | 1274 | 0 | 0 | 236 | 1 |
| kernel-with-fallback | 1519 | 1274 | 1511 | 1274 | 0 | 0 | 236 | 1 |

## compute-engine

| Family | Cases | Pass, certified | Pass, unchecked | Wrong¹ | Unsupported | Incomplete answer | Unverified | No answer | Not yet attempted | Certified without verdict | Underdetermined by statement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 34 | 33 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| C | 13 | 9 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 |
| D | 23 | 14 | 1 | 0 | 4 | 0 | 2 | 2 | 0 | 0 | 0 |
| E | 114 | 23 | 6 | 1 | 9 | 10 | 12 | 53 | 0 | 0 | 0 |
| F | 639 | 11 | 7 | 5 | 0 | 0 | 6 | 603 | 0 | 6 | 1 |
| G | 37 | 0 | 0 | 0 | 37 | 0 | 0 | 0 | 0 | 0 | 0 |
| H | 641 | 3 | 2 | 12 | 0 | 0 | 2 | 621 | 0 | 1 | 0 |
| I | 14 | 8 | 5 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 |
| J | 4 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |

| Interface family | Paths | JS timings recorded | Failed timing | Inapplicable | Not yet attempted |
| --- | ---: | ---: | ---: | ---: | ---: |
| A_ffi | 5 | 0 | 0 | 5 | 0 |
| A_interfaces | 16 | 8 | 0 | 8 | 0 |

## kernel

| Family | Cases | Pass, certified | Pass, unchecked | Wrong¹ | Unsupported | Incomplete answer | Unverified | No answer | Not yet attempted | Certified without verdict | Underdetermined by statement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 34 | 34 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| C | 13 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| D | 23 | 22 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 |
| E | 114 | 114 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F | 639 | 469 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 168 | 1 |
| G | 37 | 30 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 |
| H | 641 | 575 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 66 | 0 |
| I | 14 | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| J | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 |

| Interface family | Paths | JS timings recorded | Failed timing | Inapplicable | Not yet attempted |
| --- | ---: | ---: | ---: | ---: | ---: |
| A_ffi | 5 | 0 | 0 | 5 | 0 |
| A_interfaces | 16 | 8 | 0 | 8 | 0 |

## kernel-with-fallback

| Family | Cases | Pass, certified | Pass, unchecked | Wrong¹ | Unsupported | Incomplete answer | Unverified | No answer | Not yet attempted | Certified without verdict | Underdetermined by statement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 34 | 34 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| C | 13 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| D | 23 | 22 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 |
| E | 114 | 114 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F | 639 | 469 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 168 | 1 |
| G | 37 | 30 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 |
| H | 641 | 575 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 66 | 0 |
| I | 14 | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| J | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 |

| Interface family | Paths | JS timings recorded | Failed timing | Inapplicable | Not yet attempted |
| --- | ---: | ---: | ---: | ---: | ---: |
| A_ffi | 5 | 0 | 0 | 5 | 0 |
| A_interfaces | 16 | 8 | 0 | 8 | 0 |

## JavaScript interface timings

Microseconds per expansion, first call / median of nine subsequent calls in the same process. Text paths include parsing. Object paths receive a prebuilt expression. Raw nanosecond samples and host information are in the comparison records.

| Case | Input | Path | compute-engine | kernel | kernel-with-fallback |
| --- | --- | --- | ---: | ---: | ---: |
| A_interfaces1 | `(x+y)^2` | object | 13185.0 / 3195.5 | 1656.8 / 217.1 | 1969.4 / 259.0 |
| A_interfaces2 | `(x+2*y)^2` | object | 17726.7 / 2227.7 | 2124.3 / 261.8 | 2088.5 / 447.3 |
| A_interfaces3 | `(x+y)^3` | object | 21151.5 / 4513.1 | 3211.1 / 481.1 | 1822.7 / 271.0 |
| A_interfaces4 | `(x-y)^3` | object | 12023.6 / 3638.3 | 2062.7 / 394.9 | 3051.3 / 517.4 |
| A_interfaces5 | `(x+y)^2` | text | 10175.8 / 1890.3 | 3757.6 / 397.5 | 1948.3 / 191.6 |
| A_interfaces6 | `(x+2*y)^2` | text | 28859.5 / 5604.6 | 3829.0 / 476.0 | 3801.0 / 498.8 |
| A_interfaces7 | `(x+y)^3` | text | 15589.7 / 4429.3 | 2042.5 / 249.1 | 3419.0 / 402.5 |
| A_interfaces8 | `(x-y)^3` | text | 21673.2 / 5922.9 | 3870.5 / 554.1 | 2205.7 / 294.9 |

## Workloads by domain

Counts below are views of the family rows above. The D and E categories partition their executable cases. Each backend column gives two counts, pass with certification / not yet attempted.

| Domain | Cases | Compute Engine | Kernel | Kernel with fallback |
| --- | ---: | ---: | ---: | ---: |
| D · Polynomial algebra | 7 | 5 / 0 | 7 / 0 | 7 / 0 |
| D · Equations | 2 | 0 / 0 | 1 / 0 | 1 / 0 |
| D · Transforms | 3 | 0 / 0 | 3 / 0 | 3 / 0 |
| D · Calculus and differential equations | 6 | 5 / 0 | 6 / 0 | 6 / 0 |
| D · Linear algebra | 2 | 2 / 0 | 2 / 0 | 2 / 0 |
| D · Number theory | 1 | 0 / 0 | 1 / 0 | 1 / 0 |
| D · Simplification | 2 | 2 / 0 | 2 / 0 | 2 / 0 |
| E · Indefinite integrals | 9 | 0 / 0 | 9 / 0 | 9 / 0 |
| E · Definite integrals | 14 | 2 / 0 | 14 / 0 | 14 / 0 |
| E · Sums and products | 10 | 4 / 0 | 10 / 0 | 10 / 0 |
| E · Limits | 8 | 2 / 0 | 8 / 0 | 8 / 0 |
| E · Equations and inequalities | 8 | 0 / 0 | 8 / 0 | 8 / 0 |
| E · Polynomial algebra | 6 | 3 / 0 | 6 / 0 | 6 / 0 |
| E · Simplification and algebraic numbers | 14 | 6 / 0 | 14 / 0 | 14 / 0 |
| E · Differential equations | 14 | 0 / 0 | 14 / 0 | 14 / 0 |
| E · Linear algebra | 5 | 0 / 0 | 5 / 0 | 5 / 0 |
| E · Number theory | 6 | 2 / 0 | 6 / 0 | 6 / 0 |
| E · Transforms and special functions | 9 | 0 / 0 | 9 / 0 | 9 / 0 |
| E · Control | 7 | 2 / 0 | 7 / 0 | 7 / 0 |
| E · Model to Jacobian | 4 | 2 / 0 | 4 / 0 | 4 / 0 |
| ODE solves (D8, E63–E74) | 13 | 1 / 0 | 13 / 0 | 13 / 0 |
| PDE solves (transport and heat) | 2 | 0 / 0 | 2 / 0 | 2 / 0 |
| DAE solves | 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Guarded real simplification | 1 | 1 / 0 | 1 / 0 | 1 / 0 |
| Integration catalogs (F and H) | 1280 | 14 / 0 | 1044 / 0 | 1044 / 0 |

G includes 32 standard and five hard-tier systems. A_ffi times native interfaces. Standalone DAE acceptance cases are tracked in the roadmap.

¹ Wrong counts either a refuted mathematical claim or a failed benchmark check. The table below shows every valid domain certificate whose numerical benchmark did not pass.

| Case | Mode | Certified relation | Benchmark verdict |
| --- | --- | --- | --- |
| D2 | kernel | complete_solution_set | unverified |
| D2 | kernel-with-fallback | complete_solution_set | unverified |
| F4 | kernel | derivative_equals_input | unverified |
| F4 | kernel-with-fallback | derivative_equals_input | unverified |
| F13 | compute-engine | derivative_equals_input | unverified |
| F23 | compute-engine | derivative_equals_input | unverified |
| F28 | compute-engine | derivative_equals_input | unverified |
| F33 | kernel | derivative_equals_input | unverified |
| F33 | kernel-with-fallback | derivative_equals_input | unverified |
| F44 | compute-engine | derivative_equals_input | unverified |
| F46 | kernel | derivative_equals_input | unverified |
| F46 | kernel-with-fallback | derivative_equals_input | unverified |
| F47 | kernel | derivative_equals_input | unverified |
| F47 | kernel-with-fallback | derivative_equals_input | unverified |
| F62 | kernel | derivative_equals_input | unverified |
| F62 | kernel-with-fallback | derivative_equals_input | unverified |
| F67 | kernel | derivative_equals_input | unverified |
| F67 | kernel-with-fallback | derivative_equals_input | unverified |
| F97 | kernel | derivative_equals_input | unverified |
| F97 | kernel-with-fallback | derivative_equals_input | unverified |
| F155 | compute-engine | derivative_equals_input | unverified |
| F156 | compute-engine | derivative_equals_input | unverified |
| F162 | kernel | derivative_equals_input | unverified |
| F162 | kernel-with-fallback | derivative_equals_input | unverified |
| F163 | kernel | derivative_equals_input | unverified |
| F163 | kernel-with-fallback | derivative_equals_input | unverified |
| F165 | kernel | derivative_equals_input | unverified |
| F165 | kernel-with-fallback | derivative_equals_input | unverified |
| F166 | kernel | derivative_equals_input | unverified |
| F166 | kernel-with-fallback | derivative_equals_input | unverified |
| F168 | kernel | derivative_equals_input | unverified |
| F168 | kernel-with-fallback | derivative_equals_input | unverified |
| F170 | kernel | derivative_equals_input | unverified |
| F170 | kernel-with-fallback | derivative_equals_input | unverified |
| F179 | kernel | derivative_equals_input | unverified |
| F179 | kernel-with-fallback | derivative_equals_input | unverified |
| F180 | kernel | derivative_equals_input | unverified |
| F180 | kernel-with-fallback | derivative_equals_input | unverified |
| F187 | kernel | derivative_equals_input | unverified |
| F187 | kernel-with-fallback | derivative_equals_input | unverified |
| F189 | kernel | derivative_equals_input | unverified |
| F189 | kernel-with-fallback | derivative_equals_input | unverified |
| F190 | kernel | derivative_equals_input | unverified |
| F190 | kernel-with-fallback | derivative_equals_input | unverified |
| F194 | kernel | derivative_equals_input | unverified |
| F194 | kernel-with-fallback | derivative_equals_input | unverified |
| F197 | kernel | derivative_equals_input | unverified |
| F197 | kernel-with-fallback | derivative_equals_input | unverified |
| F201 | kernel | derivative_equals_input | unverified |
| F201 | kernel-with-fallback | derivative_equals_input | unverified |
| F209 | kernel | derivative_equals_input | unverified |
| F209 | kernel-with-fallback | derivative_equals_input | unverified |
| F215 | kernel | derivative_equals_input | unverified |
| F215 | kernel-with-fallback | derivative_equals_input | unverified |
| F219 | kernel | derivative_equals_input | unverified |
| F219 | kernel-with-fallback | derivative_equals_input | unverified |
| F248 | kernel | derivative_equals_input | unverified |
| F248 | kernel-with-fallback | derivative_equals_input | unverified |
| F249 | kernel | derivative_equals_input | unverified |
| F249 | kernel-with-fallback | derivative_equals_input | unverified |
| F260 | kernel | derivative_equals_input | unverified |
| F260 | kernel-with-fallback | derivative_equals_input | unverified |
| F267 | kernel | derivative_equals_input | unverified |
| F267 | kernel-with-fallback | derivative_equals_input | unverified |
| F268 | kernel | derivative_equals_input | unverified |
| F268 | kernel-with-fallback | derivative_equals_input | unverified |
| F269 | kernel | derivative_equals_input | unverified |
| F269 | kernel-with-fallback | derivative_equals_input | unverified |
| F270 | kernel | derivative_equals_input | unverified |
| F270 | kernel-with-fallback | derivative_equals_input | unverified |
| F276 | kernel | derivative_equals_input | unverified |
| F276 | kernel-with-fallback | derivative_equals_input | unverified |
| F278 | kernel | derivative_equals_input | unverified |
| F278 | kernel-with-fallback | derivative_equals_input | unverified |
| F282 | kernel | derivative_equals_input | unverified |
| F282 | kernel-with-fallback | derivative_equals_input | unverified |
| F283 | kernel | derivative_equals_input | unverified |
| F283 | kernel-with-fallback | derivative_equals_input | unverified |
| F295 | kernel | derivative_equals_input | unverified |
| F295 | kernel-with-fallback | derivative_equals_input | unverified |
| F296 | kernel | derivative_equals_input | unverified |
| F296 | kernel-with-fallback | derivative_equals_input | unverified |
| F297 | kernel | derivative_equals_input | unverified |
| F297 | kernel-with-fallback | derivative_equals_input | unverified |
| F298 | kernel | derivative_equals_input | unverified |
| F298 | kernel-with-fallback | derivative_equals_input | unverified |
| F301 | kernel | derivative_equals_input | unverified |
| F301 | kernel-with-fallback | derivative_equals_input | unverified |
| F304 | kernel | derivative_equals_input | unverified |
| F304 | kernel-with-fallback | derivative_equals_input | unverified |
| F306 | kernel | derivative_equals_input | unverified |
| F306 | kernel-with-fallback | derivative_equals_input | unverified |
| F307 | kernel | derivative_equals_input | unverified |
| F307 | kernel-with-fallback | derivative_equals_input | unverified |
| F308 | kernel | derivative_equals_input | unverified |
| F308 | kernel-with-fallback | derivative_equals_input | unverified |
| F310 | kernel | derivative_equals_input | unverified |
| F310 | kernel-with-fallback | derivative_equals_input | unverified |
| F311 | kernel | derivative_equals_input | unverified |
| F311 | kernel-with-fallback | derivative_equals_input | unverified |
| F324 | kernel | derivative_equals_input | unverified |
| F324 | kernel-with-fallback | derivative_equals_input | unverified |
| F325 | kernel | derivative_equals_input | unverified |
| F325 | kernel-with-fallback | derivative_equals_input | unverified |
| F328 | kernel | derivative_equals_input | unverified |
| F328 | kernel-with-fallback | derivative_equals_input | unverified |
| F334 | kernel | derivative_equals_input | unverified |
| F334 | kernel-with-fallback | derivative_equals_input | unverified |
| F335 | kernel | derivative_equals_input | unverified |
| F335 | kernel-with-fallback | derivative_equals_input | unverified |
| F344 | kernel | derivative_equals_input | unverified |
| F344 | kernel-with-fallback | derivative_equals_input | unverified |
| F346 | kernel | derivative_equals_input | unverified |
| F346 | kernel-with-fallback | derivative_equals_input | unverified |
| F347 | kernel | derivative_equals_input | unverified |
| F347 | kernel-with-fallback | derivative_equals_input | unverified |
| F349 | kernel | derivative_equals_input | wrong |
| F349 | kernel-with-fallback | derivative_equals_input | wrong |
| F354 | kernel | derivative_equals_input | unverified |
| F354 | kernel-with-fallback | derivative_equals_input | unverified |
| F355 | kernel | derivative_equals_input | unverified |
| F355 | kernel-with-fallback | derivative_equals_input | unverified |
| F357 | kernel | derivative_equals_input | unverified |
| F357 | kernel-with-fallback | derivative_equals_input | unverified |
| F360 | kernel | derivative_equals_input | unverified |
| F360 | kernel-with-fallback | derivative_equals_input | unverified |
| F362 | kernel | derivative_equals_input | unverified |
| F362 | kernel-with-fallback | derivative_equals_input | unverified |
| F364 | kernel | derivative_equals_input | unverified |
| F364 | kernel-with-fallback | derivative_equals_input | unverified |
| F365 | kernel | derivative_equals_input | unverified |
| F365 | kernel-with-fallback | derivative_equals_input | unverified |
| F366 | kernel | derivative_equals_input | unverified |
| F366 | kernel-with-fallback | derivative_equals_input | unverified |
| F367 | kernel | derivative_equals_input | unverified |
| F367 | kernel-with-fallback | derivative_equals_input | unverified |
| F368 | kernel | derivative_equals_input | unverified |
| F368 | kernel-with-fallback | derivative_equals_input | unverified |
| F369 | kernel | derivative_equals_input | unverified |
| F369 | kernel-with-fallback | derivative_equals_input | unverified |
| F371 | kernel | derivative_equals_input | unverified |
| F371 | kernel-with-fallback | derivative_equals_input | unverified |
| F373 | kernel | derivative_equals_input | unverified |
| F373 | kernel-with-fallback | derivative_equals_input | unverified |
| F375 | kernel | derivative_equals_input | unverified |
| F375 | kernel-with-fallback | derivative_equals_input | unverified |
| F391 | kernel | derivative_equals_input | unverified |
| F391 | kernel-with-fallback | derivative_equals_input | unverified |
| F400 | kernel | derivative_equals_input | unverified |
| F400 | kernel-with-fallback | derivative_equals_input | unverified |
| F401 | kernel | derivative_equals_input | unverified |
| F401 | kernel-with-fallback | derivative_equals_input | unverified |
| F408 | kernel | derivative_equals_input | unverified |
| F408 | kernel-with-fallback | derivative_equals_input | unverified |
| F412 | kernel | derivative_equals_input | unverified |
| F412 | kernel-with-fallback | derivative_equals_input | unverified |
| F414 | kernel | derivative_equals_input | unverified |
| F414 | kernel-with-fallback | derivative_equals_input | unverified |
| F422 | kernel | derivative_equals_input | unverified |
| F422 | kernel-with-fallback | derivative_equals_input | unverified |
| F423 | kernel | derivative_equals_input | unverified |
| F423 | kernel-with-fallback | derivative_equals_input | unverified |
| F425 | kernel | derivative_equals_input | unverified |
| F425 | kernel-with-fallback | derivative_equals_input | unverified |
| F426 | kernel | derivative_equals_input | unverified |
| F426 | kernel-with-fallback | derivative_equals_input | unverified |
| F427 | kernel | derivative_equals_input | unverified |
| F427 | kernel-with-fallback | derivative_equals_input | unverified |
| F428 | kernel | derivative_equals_input | unverified |
| F428 | kernel-with-fallback | derivative_equals_input | unverified |
| F429 | kernel | derivative_equals_input | unverified |
| F429 | kernel-with-fallback | derivative_equals_input | unverified |
| F432 | kernel | derivative_equals_input | unverified |
| F432 | kernel-with-fallback | derivative_equals_input | unverified |
| F433 | kernel | derivative_equals_input | unverified |
| F433 | kernel-with-fallback | derivative_equals_input | unverified |
| F434 | kernel | derivative_equals_input | unverified |
| F434 | kernel-with-fallback | derivative_equals_input | unverified |
| F436 | kernel | derivative_equals_input | unverified |
| F436 | kernel-with-fallback | derivative_equals_input | unverified |
| F437 | kernel | derivative_equals_input | unverified |
| F437 | kernel-with-fallback | derivative_equals_input | unverified |
| F438 | kernel | derivative_equals_input | unverified |
| F438 | kernel-with-fallback | derivative_equals_input | unverified |
| F445 | kernel | derivative_equals_input | unverified |
| F445 | kernel-with-fallback | derivative_equals_input | unverified |
| F447 | kernel | derivative_equals_input | unverified |
| F447 | kernel-with-fallback | derivative_equals_input | unverified |
| F451 | kernel | derivative_equals_input | unverified |
| F451 | kernel-with-fallback | derivative_equals_input | unverified |
| F452 | kernel | derivative_equals_input | unverified |
| F452 | kernel-with-fallback | derivative_equals_input | unverified |
| F454 | kernel | derivative_equals_input | unverified |
| F454 | kernel-with-fallback | derivative_equals_input | unverified |
| F458 | kernel | derivative_equals_input | unverified |
| F458 | kernel-with-fallback | derivative_equals_input | unverified |
| F459 | kernel | derivative_equals_input | unverified |
| F459 | kernel-with-fallback | derivative_equals_input | unverified |
| F463 | kernel | derivative_equals_input | unverified |
| F463 | kernel-with-fallback | derivative_equals_input | unverified |
| F464 | kernel | derivative_equals_input | unverified |
| F464 | kernel-with-fallback | derivative_equals_input | unverified |
| F465 | kernel | derivative_equals_input | unverified |
| F465 | kernel-with-fallback | derivative_equals_input | unverified |
| F466 | kernel | derivative_equals_input | unverified |
| F466 | kernel-with-fallback | derivative_equals_input | unverified |
| F469 | kernel | derivative_equals_input | unverified |
| F469 | kernel-with-fallback | derivative_equals_input | unverified |
| F470 | kernel | derivative_equals_input | unverified |
| F470 | kernel-with-fallback | derivative_equals_input | unverified |
| F471 | kernel | derivative_equals_input | unverified |
| F471 | kernel-with-fallback | derivative_equals_input | unverified |
| F474 | kernel | derivative_equals_input | unverified |
| F474 | kernel-with-fallback | derivative_equals_input | unverified |
| F476 | kernel | derivative_equals_input | unverified |
| F476 | kernel-with-fallback | derivative_equals_input | unverified |
| F479 | kernel | derivative_equals_input | unverified |
| F479 | kernel-with-fallback | derivative_equals_input | unverified |
| F482 | kernel | derivative_equals_input | unverified |
| F482 | kernel-with-fallback | derivative_equals_input | unverified |
| F500 | kernel | derivative_equals_input | unverified |
| F500 | kernel-with-fallback | derivative_equals_input | unverified |
| F510 | kernel | derivative_equals_input | unverified |
| F510 | kernel-with-fallback | derivative_equals_input | unverified |
| F517 | kernel | derivative_equals_input | unverified |
| F517 | kernel-with-fallback | derivative_equals_input | unverified |
| F519 | kernel | derivative_equals_input | unverified |
| F519 | kernel-with-fallback | derivative_equals_input | unverified |
| F522 | kernel | derivative_equals_input | unverified |
| F522 | kernel-with-fallback | derivative_equals_input | unverified |
| F525 | kernel | derivative_equals_input | unverified |
| F525 | kernel-with-fallback | derivative_equals_input | unverified |
| F529 | kernel | derivative_equals_input | unverified |
| F529 | kernel-with-fallback | derivative_equals_input | unverified |
| F541 | kernel | derivative_equals_input | unverified |
| F541 | kernel-with-fallback | derivative_equals_input | unverified |
| F542 | kernel | derivative_equals_input | unverified |
| F542 | kernel-with-fallback | derivative_equals_input | unverified |
| F543 | kernel | derivative_equals_input | unverified |
| F543 | kernel-with-fallback | derivative_equals_input | unverified |
| F545 | kernel | derivative_equals_input | unverified |
| F545 | kernel-with-fallback | derivative_equals_input | unverified |
| F548 | kernel | derivative_equals_input | unverified |
| F548 | kernel-with-fallback | derivative_equals_input | unverified |
| F551 | kernel | derivative_equals_input | unverified |
| F551 | kernel-with-fallback | derivative_equals_input | unverified |
| F552 | kernel | derivative_equals_input | unverified |
| F552 | kernel-with-fallback | derivative_equals_input | unverified |
| F561 | kernel | derivative_equals_input | unverified |
| F561 | kernel-with-fallback | derivative_equals_input | unverified |
| F562 | kernel | derivative_equals_input | unverified |
| F562 | kernel-with-fallback | derivative_equals_input | unverified |
| F563 | kernel | derivative_equals_input | unverified |
| F563 | kernel-with-fallback | derivative_equals_input | unverified |
| F564 | kernel | derivative_equals_input | unverified |
| F564 | kernel-with-fallback | derivative_equals_input | unverified |
| F566 | kernel | derivative_equals_input | unverified |
| F566 | kernel-with-fallback | derivative_equals_input | unverified |
| F567 | kernel | derivative_equals_input | unverified |
| F567 | kernel-with-fallback | derivative_equals_input | unverified |
| F568 | kernel | derivative_equals_input | unverified |
| F568 | kernel-with-fallback | derivative_equals_input | unverified |
| F571 | kernel | derivative_equals_input | unverified |
| F571 | kernel-with-fallback | derivative_equals_input | unverified |
| F574 | kernel | derivative_equals_input | unverified |
| F574 | kernel-with-fallback | derivative_equals_input | unverified |
| F576 | kernel | derivative_equals_input | unverified |
| F576 | kernel-with-fallback | derivative_equals_input | unverified |
| F577 | kernel | derivative_equals_input | unverified |
| F577 | kernel-with-fallback | derivative_equals_input | unverified |
| F578 | kernel | derivative_equals_input | unverified |
| F578 | kernel-with-fallback | derivative_equals_input | unverified |
| F580 | kernel | derivative_equals_input | unverified |
| F580 | kernel-with-fallback | derivative_equals_input | unverified |
| F581 | kernel | derivative_equals_input | unverified |
| F581 | kernel-with-fallback | derivative_equals_input | unverified |
| F582 | kernel | derivative_equals_input | unverified |
| F582 | kernel-with-fallback | derivative_equals_input | unverified |
| F583 | kernel | derivative_equals_input | unverified |
| F583 | kernel-with-fallback | derivative_equals_input | unverified |
| F584 | kernel | derivative_equals_input | unverified |
| F584 | kernel-with-fallback | derivative_equals_input | unverified |
| F588 | kernel | derivative_equals_input | unverified |
| F588 | kernel-with-fallback | derivative_equals_input | unverified |
| F591 | kernel | derivative_equals_input | unverified |
| F591 | kernel-with-fallback | derivative_equals_input | unverified |
| F595 | kernel | derivative_equals_input | unverified |
| F595 | kernel-with-fallback | derivative_equals_input | unverified |
| F596 | kernel | derivative_equals_input | unverified |
| F596 | kernel-with-fallback | derivative_equals_input | unverified |
| F597 | kernel | derivative_equals_input | unverified |
| F597 | kernel-with-fallback | derivative_equals_input | unverified |
| F600 | kernel | derivative_equals_input | unverified |
| F600 | kernel-with-fallback | derivative_equals_input | unverified |
| F607 | kernel | derivative_equals_input | unverified |
| F607 | kernel-with-fallback | derivative_equals_input | unverified |
| F609 | kernel | derivative_equals_input | unverified |
| F609 | kernel-with-fallback | derivative_equals_input | unverified |
| F610 | kernel | derivative_equals_input | unverified |
| F610 | kernel-with-fallback | derivative_equals_input | unverified |
| F611 | kernel | derivative_equals_input | unverified |
| F611 | kernel-with-fallback | derivative_equals_input | unverified |
| F612 | kernel | derivative_equals_input | unverified |
| F612 | kernel-with-fallback | derivative_equals_input | unverified |
| F613 | kernel | derivative_equals_input | unverified |
| F613 | kernel-with-fallback | derivative_equals_input | unverified |
| F614 | kernel | derivative_equals_input | unverified |
| F614 | kernel-with-fallback | derivative_equals_input | unverified |
| F615 | kernel | derivative_equals_input | unverified |
| F615 | kernel-with-fallback | derivative_equals_input | unverified |
| F616 | kernel | derivative_equals_input | unverified |
| F616 | kernel-with-fallback | derivative_equals_input | unverified |
| F617 | kernel | derivative_equals_input | unverified |
| F617 | kernel-with-fallback | derivative_equals_input | unverified |
| F618 | kernel | derivative_equals_input | unverified |
| F618 | kernel-with-fallback | derivative_equals_input | unverified |
| F619 | kernel | derivative_equals_input | unverified |
| F619 | kernel-with-fallback | derivative_equals_input | unverified |
| F620 | kernel | derivative_equals_input | unverified |
| F620 | kernel-with-fallback | derivative_equals_input | unverified |
| F621 | kernel | derivative_equals_input | unsolved |
| F621 | kernel-with-fallback | derivative_equals_input | unsolved |
| F622 | kernel | derivative_equals_input | unverified |
| F622 | kernel-with-fallback | derivative_equals_input | unverified |
| F623 | kernel | derivative_equals_input | unverified |
| F623 | kernel-with-fallback | derivative_equals_input | unverified |
| F624 | kernel | derivative_equals_input | unverified |
| F624 | kernel-with-fallback | derivative_equals_input | unverified |
| F628 | kernel | derivative_equals_input | unverified |
| F628 | kernel-with-fallback | derivative_equals_input | unverified |
| F629 | kernel | derivative_equals_input | unverified |
| F629 | kernel-with-fallback | derivative_equals_input | unverified |
| F630 | kernel | derivative_equals_input | unverified |
| F630 | kernel-with-fallback | derivative_equals_input | unverified |
| F631 | kernel | derivative_equals_input | unverified |
| F631 | kernel-with-fallback | derivative_equals_input | unverified |
| F632 | kernel | derivative_equals_input | unverified |
| F632 | kernel-with-fallback | derivative_equals_input | unverified |
| F633 | kernel | derivative_equals_input | unverified |
| F633 | kernel-with-fallback | derivative_equals_input | unverified |
| F634 | kernel | derivative_equals_input | unverified |
| F634 | kernel-with-fallback | derivative_equals_input | unverified |
| F635 | kernel | derivative_equals_input | unverified |
| F635 | kernel-with-fallback | derivative_equals_input | unverified |
| F636 | kernel | derivative_equals_input | unverified |
| F636 | kernel-with-fallback | derivative_equals_input | unverified |
| H1 | compute-engine | derivative_equals_input | unverified |
| H4 | kernel | derivative_equals_input | unverified |
| H4 | kernel-with-fallback | derivative_equals_input | unverified |
| H20 | kernel | derivative_equals_input | unverified |
| H20 | kernel-with-fallback | derivative_equals_input | unverified |
| H44 | kernel | derivative_equals_input | unverified |
| H44 | kernel-with-fallback | derivative_equals_input | unverified |
| H55 | kernel | derivative_equals_input | unverified |
| H55 | kernel-with-fallback | derivative_equals_input | unverified |
| H98 | kernel | derivative_equals_input | unverified |
| H98 | kernel-with-fallback | derivative_equals_input | unverified |
| H252 | kernel | derivative_equals_input | unverified |
| H252 | kernel-with-fallback | derivative_equals_input | unverified |
| H253 | kernel | derivative_equals_input | unverified |
| H253 | kernel-with-fallback | derivative_equals_input | unverified |
| H274 | kernel | derivative_equals_input | unverified |
| H274 | kernel-with-fallback | derivative_equals_input | unverified |
| H275 | kernel | derivative_equals_input | unverified |
| H275 | kernel-with-fallback | derivative_equals_input | unverified |
| H276 | kernel | derivative_equals_input | unverified |
| H276 | kernel-with-fallback | derivative_equals_input | unverified |
| H277 | kernel | derivative_equals_input | unverified |
| H277 | kernel-with-fallback | derivative_equals_input | unverified |
| H345 | kernel | derivative_equals_input | unverified |
| H345 | kernel-with-fallback | derivative_equals_input | unverified |
| H346 | kernel | derivative_equals_input | unverified |
| H346 | kernel-with-fallback | derivative_equals_input | unverified |
| H347 | kernel | derivative_equals_input | unverified |
| H347 | kernel-with-fallback | derivative_equals_input | unverified |
| H349 | kernel | derivative_equals_input | unverified |
| H349 | kernel-with-fallback | derivative_equals_input | unverified |
| H350 | kernel | derivative_equals_input | unverified |
| H350 | kernel-with-fallback | derivative_equals_input | unverified |
| H352 | kernel | derivative_equals_input | unverified |
| H352 | kernel-with-fallback | derivative_equals_input | unverified |
| H355 | kernel | derivative_equals_input | unverified |
| H355 | kernel-with-fallback | derivative_equals_input | unverified |
| H356 | kernel | derivative_equals_input | unverified |
| H356 | kernel-with-fallback | derivative_equals_input | unverified |
| H358 | kernel | derivative_equals_input | unverified |
| H358 | kernel-with-fallback | derivative_equals_input | unverified |
| H359 | kernel | derivative_equals_input | unverified |
| H359 | kernel-with-fallback | derivative_equals_input | unverified |
| H361 | kernel | derivative_equals_input | unverified |
| H361 | kernel-with-fallback | derivative_equals_input | unverified |
| H363 | kernel | derivative_equals_input | unverified |
| H363 | kernel-with-fallback | derivative_equals_input | unverified |
| H364 | kernel | derivative_equals_input | unverified |
| H364 | kernel-with-fallback | derivative_equals_input | unverified |
| H369 | kernel | derivative_equals_input | unverified |
| H369 | kernel-with-fallback | derivative_equals_input | unverified |
| H370 | kernel | derivative_equals_input | unverified |
| H370 | kernel-with-fallback | derivative_equals_input | unverified |
| H371 | kernel | derivative_equals_input | unverified |
| H371 | kernel-with-fallback | derivative_equals_input | unverified |
| H386 | kernel | derivative_equals_input | unverified |
| H386 | kernel-with-fallback | derivative_equals_input | unverified |
| H387 | kernel | derivative_equals_input | unverified |
| H387 | kernel-with-fallback | derivative_equals_input | unverified |
| H390 | kernel | derivative_equals_input | unverified |
| H390 | kernel-with-fallback | derivative_equals_input | unverified |
| H391 | kernel | derivative_equals_input | unverified |
| H391 | kernel-with-fallback | derivative_equals_input | unverified |
| H393 | kernel | derivative_equals_input | unverified |
| H393 | kernel-with-fallback | derivative_equals_input | unverified |
| H394 | kernel | derivative_equals_input | unverified |
| H394 | kernel-with-fallback | derivative_equals_input | unverified |
| H398 | kernel | derivative_equals_input | unverified |
| H398 | kernel-with-fallback | derivative_equals_input | unverified |
| H399 | kernel | derivative_equals_input | unverified |
| H399 | kernel-with-fallback | derivative_equals_input | unverified |
| H400 | kernel | derivative_equals_input | unverified |
| H400 | kernel-with-fallback | derivative_equals_input | unverified |
| H401 | kernel | derivative_equals_input | unverified |
| H401 | kernel-with-fallback | derivative_equals_input | unverified |
| H404 | kernel | derivative_equals_input | unverified |
| H404 | kernel-with-fallback | derivative_equals_input | unverified |
| H405 | kernel | derivative_equals_input | unverified |
| H405 | kernel-with-fallback | derivative_equals_input | unverified |
| H426 | kernel | derivative_equals_input | unverified |
| H426 | kernel-with-fallback | derivative_equals_input | unverified |
| H427 | kernel | derivative_equals_input | unverified |
| H427 | kernel-with-fallback | derivative_equals_input | unverified |
| H428 | kernel | derivative_equals_input | unverified |
| H428 | kernel-with-fallback | derivative_equals_input | unverified |
| H429 | kernel | derivative_equals_input | unverified |
| H429 | kernel-with-fallback | derivative_equals_input | unverified |
| H430 | kernel | derivative_equals_input | unverified |
| H430 | kernel-with-fallback | derivative_equals_input | unverified |
| H431 | kernel | derivative_equals_input | unverified |
| H431 | kernel-with-fallback | derivative_equals_input | unverified |
| H433 | kernel | derivative_equals_input | unverified |
| H433 | kernel-with-fallback | derivative_equals_input | unverified |
| H434 | kernel | derivative_equals_input | unverified |
| H434 | kernel-with-fallback | derivative_equals_input | unverified |
| H435 | kernel | derivative_equals_input | unverified |
| H435 | kernel-with-fallback | derivative_equals_input | unverified |
| H451 | kernel | derivative_equals_input | unverified |
| H451 | kernel-with-fallback | derivative_equals_input | unverified |
| H452 | kernel | derivative_equals_input | unverified |
| H452 | kernel-with-fallback | derivative_equals_input | unverified |
| H453 | kernel | derivative_equals_input | unverified |
| H453 | kernel-with-fallback | derivative_equals_input | unverified |
| H479 | kernel | derivative_equals_input | unverified |
| H479 | kernel-with-fallback | derivative_equals_input | unverified |
| H481 | kernel | derivative_equals_input | unverified |
| H481 | kernel-with-fallback | derivative_equals_input | unverified |
| H493 | kernel | derivative_equals_input | unverified |
| H493 | kernel-with-fallback | derivative_equals_input | unverified |
| H498 | kernel | derivative_equals_input | unverified |
| H498 | kernel-with-fallback | derivative_equals_input | unverified |
| H500 | kernel | derivative_equals_input | unverified |
| H500 | kernel-with-fallback | derivative_equals_input | unverified |
| H502 | kernel | derivative_equals_input | unverified |
| H502 | kernel-with-fallback | derivative_equals_input | unverified |
| H504 | kernel | derivative_equals_input | unverified |
| H504 | kernel-with-fallback | derivative_equals_input | unverified |
| H506 | kernel | derivative_equals_input | unverified |
| H506 | kernel-with-fallback | derivative_equals_input | unverified |
| H507 | kernel | derivative_equals_input | unverified |
| H507 | kernel-with-fallback | derivative_equals_input | unverified |
| H508 | kernel | derivative_equals_input | unverified |
| H508 | kernel-with-fallback | derivative_equals_input | unverified |
| H509 | kernel | derivative_equals_input | unverified |
| H509 | kernel-with-fallback | derivative_equals_input | unverified |
| H510 | kernel | derivative_equals_input | unverified |
| H510 | kernel-with-fallback | derivative_equals_input | unverified |
| H511 | kernel | derivative_equals_input | unverified |
| H511 | kernel-with-fallback | derivative_equals_input | unverified |
| H587 | kernel | derivative_equals_input | unverified |
| H587 | kernel-with-fallback | derivative_equals_input | unverified |
| H632 | kernel | derivative_equals_input | unverified |
| H632 | kernel-with-fallback | derivative_equals_input | unverified |
| J4 | kernel | complete_solution_set | unverified |
| J4 | kernel-with-fallback | complete_solution_set | unverified |

## Integration certificates by family

Counts include all mathematically proven results in the stated real domain, for every benchmark verdict.

| Family | Compute Engine | Kernel | Kernel with fallback |
| --- | ---: | ---: | ---: |
| F | 17 | 638 | 638 |
| H | 4 | 641 | 641 |

## Unsolved Gröbner systems

| Recorded limit | Cases | Workload indices |
| --- | ---: | --- |
| Buchberger term-operation budget exhausted | 6 | G17, G18, G33, G34, G36, G37 |
| Exact coefficient exceeds 2048 bits | 1 | G35 |

## Most frequent F/H input forms awaiting a kernel certificate

Groups count measured inputs with the same operator structure after replacing constant subexpressions and sorting sums and products. Each row shows one original expression. Individual exponents, coefficient dependencies, domains and guards must be checked for each input.

| Example input | F | H | Pass, unchecked | Indices |
| --- | ---: | ---: | ---: | --- |
| `cos(a+b*x)*Derivative(-2)(f)(x)` | 1 | 0 | 0 | F608 |

Run `node benchmarks/integration-priorities.mjs` to list all groups and indices offline.
