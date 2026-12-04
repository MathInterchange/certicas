# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project follows [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- General forward unilateral Laplace transform for any combination of `t^j e^(at)` times `cos`, `sin`, `cosh`, `sinh` of `ωt` (ω rational or `√e`) and Dirac terms at 0. The result is a rational function with its half-plane of absolute convergence, proven only when the stated half-plane is exact.

- General unilateral Z-transform in both directions. Forward: sums of Kronecker deltas, `n^j a^n` and `n^j ρ^n cos(nθ)`, `n^j ρ^n sin(nθ)` give a rational function with its region `|z| > R`. Inverse: rational functions whose denominator splits over ℚ into linear factors and quadratic factors with complex roots, with any multiplicity; angles are written as multiples of π when the cosine is known, otherwise with `Arccos`. Each result is checked by transforming the sequence exactly and comparing over ℚ(z).
- The Laplace distribution convention in traces now also cites the published OpenSymbolicRules draft (Specification e7abe3d, `docs/distributions-profile.md`).

### Changed

- Square roots in transform results are simplified (`√(3/4)` becomes `(1/2)·√3`), and products are flattened.

- Inverse Laplace transforms of improper rational functions: the polynomial part becomes Dirac distributions δ^(k) at 0, written `["Dirac", k, 0]` (provisional OpenSymbolicRules profile names), next to the causal regular part. With the lower limit 0⁻, each δ^(k) transforms to s^k; the trace records this convention and, until OpenSymbolicRules publishes its distribution rules, cites no OSR rule for that part.

- General inverse unilateral Laplace transform of strictly proper rational functions whose denominator splits over ℚ into linear and quadratic factors, with any multiplicity up to degree 12. The result combines t^j e^(at) with cos, sin, cosh and sinh modes, including irrational frequencies such as √2. The checker transforms every submitted mode back and compares the sum with the input exactly; the trace states the half-plane of absolute convergence.

- The public `evaluate` API exposes existing checked methods through `compute`: forward and inverse unilateral Laplace transforms, unilateral Z-transforms of polynomial sequences, Taylor jets, partial fractions, reduced Groebner bases over ℚ, real equation solving and real limits. Requests may declare complex variables (`"C"`) and ask for the matching relation (`taylor_expansion`, `has_unilateral_laplace_transform`, `has_unilateral_z_transform`, `complete_solution_set`, `reduced_groebner_basis_of_ideal`). [API](docs/cascad-integration.md)

- Supplementary numerical and exact checks for every certified answer without a benchmark verdict, with domain and step-size diagnostics.
- A replayable rational certificate for the 512-dimensional Eco11 quotient after eliminating the scale, a rational length-32 summand of Katsura10, and bounded block-merge and cyclic symmetry trials.
- Final bounded Gröbner trials with a replayable rational CRT separator for G35, 130 independently checked target-order relations through degree four for G36, and a measured degree-seven continuation for G37. [Per-system results](benchmarks/README.md#final-disposition-of-the-seven-gröbner-systems)

## [0.2.0] - 2026-12-03

[Release summary (French)](docs/release-0.2.0.fr.md)

### Added

- Certified graded reverse lexicographic bases for square prime-field systems with a finite leading-form quotient. The kernel now solves Katsura8 over the benchmark prime (G8).
- Hilbert-function guidance for dense finite-field systems, including a certified 272-row basis of Katsura9 (G10).
- Rational reconstruction with exact fraction-free membership checks for Katsura8 over ℚ (G7).
- Rational Katsura9 (G9) now has an exact 272-row membership certificate under the existing 2,048-bit coefficient limit.

## [0.1.0] - 2026-12-03

[Release summary (French)](docs/release-0.1.0.fr.md)

### Changed

- Browser `evaluate` resolves to a result and trace or a structured error. The optional time and memory limits apply to an isolated execution per request.

### Added

- Offline ES2022 entry points for the browser and module Workers, with TypeScript declarations, claim-bound step traces, request limits and structured errors.
- Exact change-of-order certificates for finite rational quotients and reciprocal-factor interpolation for Eco10 over the rationals and its declared prime field.
- Per-family acceptance results, independent domain audits, OSR conformance replay and SHA-256 checksums for the reproducible distribution.

- Checked logarithmic, elliptic and Fresnel-product reductions and separate non-elementarity assessments.

- Exact directional derivatives at safe-integer points and directions for
  real maps, including rectangular Jacobians.
- Checking learner-submitted differentiation steps, with the path to the first
  refuted or unresolved prerequisite.
- Step-by-step differentiation traces and a terminal command for the guided
  differentiation prototype.
