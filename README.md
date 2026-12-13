# la-stack

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18158926.svg)](https://doi.org/10.5281/zenodo.18158926)
[![Crates.io](https://badgen.net/crates/v/la-stack)](https://crates.io/crates/la-stack)
[![Downloads](https://badgen.net/crates/d/la-stack)](https://crates.io/crates/la-stack)
[![License](https://badgen.net/github/license/acgetchell/la-stack)](https://github.com/acgetchell/la-stack/blob/main/LICENSE)
[![Docs.rs](https://docs.rs/la-stack/badge.svg)](https://docs.rs/la-stack)<br>
[![CI][ci-badge]][ci-workflow]
[![Clippy][clippy-badge]][clippy-workflow]
[![codecov](https://codecov.io/gh/acgetchell/la-stack/graph/badge.svg?token=4eKXa5QjuZ)](https://codecov.io/gh/acgetchell/la-stack)<br>
[![CodeQL][codeql-badge]][codeql-workflow]
[![Audit dependencies][audit-badge]][audit-workflow]
[![zizmor][zizmor-badge]][zizmor-workflow]
[![Repository Rule SARIF][semgrep-badge]][semgrep-workflow]

![la-stack](https://raw.githubusercontent.com/acgetchell/la-stack/main/docs/assets/la-stack.jpg)

Fast, stack-allocated linear algebra for fixed dimensions in Rust.

This crate grew from the need to support [`delaunay`](https://crates.io/crates/delaunay) with fast, stack-allocated linear algebra primitives and algorithms
while keeping the API intentionally small and explicit.

## Contents

- [Introduction](#-introduction)
- [Use this crate when](#-use-this-crate-when)
- [Quickstart](#-quickstart)
- [Scalar and bounded-value types](#-scalar-and-bounded-value-types)
- [API at a glance](#-api-at-a-glance)
- [Features](#-features)
  - [Adaptive determinant filtering (D ≤ 4)](#adaptive-determinant-filtering-d--4)
  - [Certified dot products and affine differences](#certified-dot-products-and-affine-differences)
  - [Compile-time determinants (D ≤ 4)](#compile-time-determinants-d--4)
  - [Exact arithmetic](#exact-arithmetic-exact-feature)
  - [LDLT determinant](#ldlt-determinant)
  - [LU solve](#lu-solve)
  - [Outward-rounded interval determinants](#outward-rounded-interval-determinants)
  - [Overflow-safe Euclidean norms](#overflow-safe-euclidean-norms)
  - [Unsigned vector angles](#unsigned-vector-angles)
- [Mathematical basis](#-mathematical-basis)
- [Design goals](#-design-goals)
- [Anti-goals](#-anti-goals)
- [Documentation Map](#documentation-map)
- [Examples](#-examples)
- [Benchmarks](#-benchmarks-vs-nalgebrafaer)
- [Contributing](#-contributing)
- [Citation](#-citation)
- [References](#-references)
- [AI Agents](#-ai-agents)
- [License](#-license)

## 📐 Introduction

`la-stack` provides const-generic linear algebra and focused exact-arithmetic
kernels. Its floating-point core uses stack-backed storage; arbitrary-precision
values and sparse polynomials use heap allocation.

- `column_basis(&[[f64; C]; R], tolerance)` for rectangular column selection
  with explicit absolute tolerance and a provisional numerical rank;
  exact certification of the selected basis remains the caller's responsibility
- `DeterminantWithErrorBound` for a closed-form estimate, its certified
  absolute error bound, and a nonzero sign test through D=4
- `gram_matrix(&[Vector<N>; M])` for allocation-free `Matrix<M>` construction
  from pairwise vector inner products, with bit-for-bit symmetry. Gram matrices
  encode lengths and angles and support simplex/facet volume calculations; see
  [Gram matrices and geometric measures][refs-gram].
  Each independent dot product is checked once;
  rounding has no certified error bound. Positive definiteness or affine
  independence requires independent proof from the caller; successful
  floating-point factorization is not a certificate.
- `Interval` and `IntervalMatrix<const D: usize>` for outward-rounded,
  proof-bearing arithmetic, including division and reciprocals for zero-free
  divisors, linear solution enclosures, and determinant filters through D=7.
  Inconclusive solves and finite-range failures require caller fallback
- `Ldlt<const D: usize>` for no-pivot factorization intended for exactly
  symmetric positive-definite matrices (solve + det; typed pivot diagnostics)
- `Lu<const D: usize>` for LU factorization with partial pivoting (solve + det)
- `Matrix<const D: usize>` for fixed-size square `f64` matrices backed by `[[f64; D]; D]`
- `RationalVector<const D: usize>` and `RationalMatrix<const D: usize>` for
  exact rational inputs behind the optional `"exact"` feature; vector `dot`
  and the checked `rational_dot` slice adapter preserve exact products at any length
- `ScalarWithErrorBound` for proof-bearing fixed-vector dot products and
  affine differences over finite `f64` inputs
- `SparsePolynomial` and `polynomial_determinant` for exact sparse rational
  polynomial determinants through order eight behind `"exact"`, with explicit
  work budgets and caller-owned perturbation encodings
- `Vector<const D: usize>` for fixed-length `f64` vectors backed by `[f64; D]`
- `VectorAngle::angle` on coordinate slices and `Vector::angle` for allocation-free,
  unsigned vector angles with arbitrary finite nonzero magnitudes

## ✅ Use this crate when

- Robust predicates matter for geometry-style workloads near degeneracy
- Stack allocation and `Copy` value semantics fit your data flow
- You need a certified sign or threshold comparison for a fixed-vector dot
  product or `axis · (left - right)` expression
- You need a cheap, sound interval filter for determinant expressions assembled
  from rounded binary64 operations
- You need exact determinants, exact determinant signs, or exact linear solves
  for fixed-size systems
- You need exact dot products of rational vectors or borrowed slices without
  an intermediate `f64` conversion
- You need exact sparse polynomial determinants through order eight, with
  explicit work budgets and caller-defined perturbation encodings
- You need interval solution enclosures for small fixed-size linear systems,
  with explicit inconclusive outcomes for fallback
- You need provisional column selection for a rectangular matrix before
  independently certifying the selected basis
- You prefer a default build with no runtime dependencies
- You want explicit LU / LDLT / determinant APIs rather than a broad algebra toolkit
- Your matrices and vectors have small, fixed dimensions known at compile time

## 🚀 Quickstart

This checkout requires Rust 1.100.1 or newer. The installation examples and
[API reference][api-reference] target the latest published release. On
`main`, see the [changelog][changelog] for changes since that release.

Add this to your `Cargo.toml`:

```toml
[dependencies]
la-stack = "0.5.4"
```

### Solve a 5×5 system

This system has solution `[1, 2, 3, 4, 5]` and requires partial pivoting:

```rust
use la_stack::prelude::*;

fn main() -> Result<(), LaError> {
    // The zero leading entry requires LU pivoting.
    let a = Matrix::<5>::try_from_rows([
        [0.0, 2.0, -1.0, 1.0, 3.0],
        [4.0, -1.0, 2.0, 0.0, 1.0],
        [1.0, 3.0, 5.0, -2.0, 0.0],
        [2.0, 0.0, -1.0, 4.0, 1.0],
        [-1.0, 2.0, 0.0, 1.0, 6.0],
    ])?;
    let b = Vector::try_new([20.0, 13.0, 14.0, 20.0, 37.0])?;
    let x = a.lu(DEFAULT_SINGULAR_TOL)?.solve(b)?;

    for (&actual, expected) in x.as_array().iter().zip([1.0, 2.0, 3.0, 4.0, 5.0]) {
        assert!((actual - expected).abs() <= 1e-12);
    }
    Ok(())
}
```

The assertion tolerance is suitable for this known example; LU does not
provide a certified solution error bound.

### Feature flags

The default build gains `DeterminantSign`, `certified_nonzero_sign()`, and
`certified_greater_than()` in 0.6. In 0.5.x, `DeterminantSign` requires
`exact` and the two comparison methods are unavailable.

- `bench`: repository-development gate used only by benchmark targets and
  benchmark-input tests; application crates should not enable it
- `default`: no runtime dependencies. Includes `DeterminantSign`, certified
  nonzero determinant signs through D=4, vector error bounds, and
  outward-rounded `Interval` and `IntervalMatrix` arithmetic
- `exact`: automatic fallback for determinant signs, exact determinants and
  solves over stored `f64` or caller-supplied `BigRational` inputs, rational
  dot products, and bounded sparse polynomial determinants

### Run the repository examples

After the [prerequisite setup][contributor-setup], discover commands and run
the complete examples, including exact determinants and solves:

```bash
just
just examples
```

Run another 5×5 pivoted solve with a different matrix and right-hand side.

```bash
cargo run --locked --example solve_5x5
```

[contributor-setup]: https://github.com/acgetchell/la-stack/blob/main/CONTRIBUTING.md#getting-started
[changelog]: https://github.com/acgetchell/la-stack/blob/main/CHANGELOG.md

## 🔢 Scalar and bounded-value types

The public point-value scalar model deliberately has two input domains:

- arbitrary-precision `BigRational` through `RationalMatrix<D>` and
  `RationalVector<D>` behind the optional `"exact"` feature;
- finite `f64` through `Matrix<D>` and `Vector<D>` for floating-point work.

`Interval` is a separate bounded-value layer over finite `f64` endpoints. It
encloses exact-real values during a small set of outward-rounded operations,
including division by intervals that exclude zero, and feeds `IntervalMatrix<D>`
determinant proofs and linear solution enclosures. It does not make `Matrix`
generic over alternate scalars or provide a general interval package.

With `exact`, `SparsePolynomial` supplies rational coefficients keyed by `u128`
exponents for bounded polynomial determinants through order eight. Its first
nonzero term uses increasing exponent order; callers own perturbation encoding
and work limits. This focused kernel retains cancellation exactly.

This is not a generic scalar-parameterized API. Exact support intentionally
covers determinant signs and values, linear solves, rational dot products,
and bounded sparse polynomial determinants. Rational results support explicit
strict or rounded conversion when an `f64` result is required. It does not promise a
`BigRational` counterpart for every floating-point helper or factorization.

Lower-precision `f32` / `f16` throughput-oriented workloads are outside the
crate's scope; they usually indicate large-matrix or accelerator-oriented use
cases better served by broader linear-algebra libraries.

## 🧩 API at a glance

Import [`la_stack::prelude::*`][api-prelude] for common types, functions, and
traits. The [worked examples][api-guide] show how to combine operations.
To browse the API for this checkout, run `cargo doc --locked --no-deps --features exact --open`.

| Capability | Main entry points |
|---|---|
| Certified determinant bounds and nonzero signs through D=4 | [`Matrix::det_direct_with_errbound`][api-det-pair], [`DeterminantWithErrorBound`][api-det-bound] |
| Certified dot and affine-difference estimates | [`ScalarWithErrorBound`][api-scalar-bound] |
| Exact rational dot products for fixed vectors or runtime-length slices¹ | [`RationalVector::dot`][api-rational-dot], [`rational_dot`][api-rational-dot-slice] |
| Exact determinant signs and values, solves, and output conversion¹ | [`Matrix::det_sign_exact`][api-det-exact-sign], [exact arithmetic examples][api-exact] |
| Exact sparse polynomial determinants through order eight¹ | [`polynomial_determinant`][api-polynomial], [`SparsePolynomial`][api-sparse-polynomial], [`PolynomialDeterminantBudget`][api-polynomial-budget] |
| Floating-point determinants and solves | [`Matrix<D>`][api-matrix], [`Lu<D>`][api-lu], [`Ldlt<D>`][api-ldlt] |
| Gram matrix construction | [`gram_matrix`][api-gram] |
| Interval arithmetic, division, and reciprocals | [`Interval`][api-interval], [`Interval::try_div`][api-interval-division], [`Interval::try_recip`][api-interval-reciprocal] |
| Interval determinant signs | [`IntervalMatrix<D>`][api-interval-matrix] |
| Interval linear solution enclosures | [`IntervalMatrix::solve`][api-interval-solve] |
| Provisional rectangular column basis and numerical rank | [`column_basis`][api-column-basis] |
| Runtime selection of a const-generic matrix dimension | [Dimension dispatch examples][api-dispatch] |
| Unsigned vector angles in radians | [`VectorAngle::angle`][api-angle], [`Vector::angle`][api-vector-angle] |
| Vector operations and norms | [`Vector<D>`][api-vector] |

[`Tolerance`][api-tolerance] validates numerical rejection thresholds.
[`LaError`][api-error] and its reason/location enums preserve structured
failure details; match non-exhaustive enums with a wildcard and struct-style
variants with `..`. See the [storage, access, and error guide][api-contracts]
for the full contracts.

¹ Requires `features = ["exact"]`.

For tested usage, see the guides to [exact dot products and column selection][guide-exact-reductions]
and [interval division and solution enclosures][guide-intervals]. Runnable workflows cover
[column selection][example-column-basis], [interval solves][example-interval-solve],
[exact rational solves and objectives][example-rational-input], and
[polynomial determinants][example-polynomial].

[api-reference]: https://docs.rs/la-stack/latest/la_stack/
[api-prelude]: https://docs.rs/la-stack/latest/la_stack/prelude/index.html
[api-guide]: https://docs.rs/la-stack/latest/la_stack/guide/index.html
[api-vector]: https://docs.rs/la-stack/latest/la_stack/struct.Vector.html
[api-angle]: https://docs.rs/la-stack/latest/la_stack/trait.VectorAngle.html#tymethod.angle
[api-vector-angle]: https://docs.rs/la-stack/latest/la_stack/struct.Vector.html#method.angle
[api-matrix]: https://docs.rs/la-stack/latest/la_stack/struct.Matrix.html
[api-lu]: https://docs.rs/la-stack/latest/la_stack/struct.Lu.html
[api-ldlt]: https://docs.rs/la-stack/latest/la_stack/struct.Ldlt.html
[api-gram]: https://docs.rs/la-stack/latest/la_stack/fn.gram_matrix.html
[api-scalar-bound]: https://docs.rs/la-stack/latest/la_stack/struct.ScalarWithErrorBound.html
[api-det-bound]: https://docs.rs/la-stack/latest/la_stack/struct.DeterminantWithErrorBound.html
[api-det-pair]: https://docs.rs/la-stack/latest/la_stack/struct.Matrix.html#method.det_direct_with_errbound
[api-det-exact-sign]: https://docs.rs/la-stack/latest/la_stack/struct.Matrix.html#method.det_sign_exact
[api-interval]: https://docs.rs/la-stack/latest/la_stack/struct.Interval.html
[api-interval-division]: https://docs.rs/la-stack/latest/la_stack/struct.Interval.html#method.try_div
[api-interval-reciprocal]: https://docs.rs/la-stack/latest/la_stack/struct.Interval.html#method.try_recip
[api-interval-matrix]: https://docs.rs/la-stack/latest/la_stack/struct.IntervalMatrix.html
[api-interval-solve]: https://docs.rs/la-stack/latest/la_stack/struct.IntervalMatrix.html#method.solve
[api-exact]: https://docs.rs/la-stack/latest/la_stack/guide/exact/index.html
[api-dispatch]: https://docs.rs/la-stack/latest/la_stack/guide/index.html#dimension-dispatch
[api-tolerance]: https://docs.rs/la-stack/latest/la_stack/struct.Tolerance.html
[api-error]: https://docs.rs/la-stack/latest/la_stack/enum.LaError.html
[api-contracts]: https://docs.rs/la-stack/latest/la_stack/guide/index.html#storage-access-and-errors
[guide-exact-reductions]: https://docs.rs/la-stack/latest/la_stack/guide/exact/index.html#exact-reductions-and-provisional-column-selection

## ✨ Features

### Adaptive determinant filtering (D ≤ 4)

With default features, [`Matrix::det_direct_with_errbound`][api-det-pair]
computes the estimate and its absolute error bound together. When a pair
is available, use `absolute_error_bound()` to read the bound or
`certified_nonzero_sign()` to test the sign. The sign test returns a
positive or negative `DeterminantSign` when `|estimate| > bound`. Otherwise
it returns `None`, even for some nonsingular matrices.

For a definitive sign, including exact zero, enable `exact` and call
[`Matrix::det_sign_exact`][api-det-exact-sign] directly. It applies the
filter where available and handles exact fallback.
[Worked examples: the floating-point filter and exact fallback][guide-adaptive].

### Certified dot products and affine differences

`dot_with_errbound()` and `dot_difference_with_errbound()` return certified
bounds for dot products and `axis · (left - right)` over the original stored
coordinates. On the certificate, `certified_greater_than(Interval::ZERO)`
tests strict positivity. Pass `Interval::point(t)?` for another threshold
or an interval enclosing a computed threshold. An undecided comparison
returns `None` and needs a fallback.
[Worked examples for positivity and affine thresholds][guide-certified].

### Compile-time determinants (D ≤ 4)

Through D=4, `det_direct()`, `det_direct_with_errbound()`, and
`certified_nonzero_sign()` can all run in `const` contexts. At runtime,
`det()` selects the closed forms automatically and uses zero-tolerance LU
for larger dimensions. A failed numerical pivot returns `LaError::Singular`.
[Compile-time example and dimension contracts][guide-compile-time].

### Exact arithmetic (`"exact"` feature)

Enable `exact` for automatic sign fallback, exact determinant values, and solves.

```toml
[dependencies]
la-stack = { version = "0.5.4", features = ["exact"] }
```

The exact methods on [`Matrix`][api-matrix] treat each stored `f64` as an
exact rational, including the [`Vector`][api-vector] passed to `solve_exact`.
Use `RationalMatrix` and `RationalVector` to preserve rational expressions
before any `f64` rounding.

Solve a linear system once with `let solution = a.solve_exact(b)?;`.
With `ExactF64Conversion` from the prelude, use `solution.try_to_f64()` for
strict conversion or `solution.to_rounded_f64()` to allow rounding. Both
borrow the same `RationalVector`.
[Worked examples: rational inputs, exact solves, and output conversion][api-exact].

### LDLT determinant

`Matrix::ldlt()` provides a square-root-free factorization for exactly symmetric
positive-definite matrices, supporting determinants and solves without pivoting.
Approximate symmetry is not sufficient, and floating-point success is not an
exact positive-definiteness certificate.
[Worked example and typed pivot diagnostics][guide-ldlt].

### LU solve

`Matrix::lu()` uses partial pivoting for general square systems. Save the
result of `a.lu(DEFAULT_SINGULAR_TOL)?` to reuse the factors for multiple
right-hand sides or a determinant. Pivot tolerances control rejection.
They provide no accuracy guarantee for the solution.
[Worked example: solving and reusing factors][guide-lu].

### Outward-rounded interval determinants

`Interval` preserves bounds while assembling differences, squares, and other
expressions, including division by zero-free intervals. `IntervalMatrix::solve()`
encloses every admitted exact-real solution, with explicit inconclusive-pivot
and finite-range failures for caller fallback. `IntervalMatrix::det_sign()`
certifies determinant signs through D=7: an enclosure separated from zero proves
its sign, and `[0, 0]` proves
exact zero. Other overlaps with zero are inconclusive and may need exact fallback.
[Worked example: lifted coordinates, range errors, and fallback][guide-intervals].

### Overflow-safe Euclidean norms

`Vector::norm()` avoids unnecessary overflow and underflow from squaring
coordinates. `norm_squared()` computes the squared norm and can overflow even
when the norm is finite. Both results remain approximate, without a certified
error bound.
[Worked example and range contracts][guide-norms].

`Matrix::norm_inf()` computes the maximum absolute row sum.

### Unsigned vector angles

Import `VectorAngle` directly or through `la_stack::prelude::*` to call
`left.angle(right)` on borrowed coordinate slices. `Vector::angle` uses finite
fixed-size storage. Both return radians in `[0, π]`, with no
allocation or matrix dispatch limit. Independent magnitude scaling supports
overflowing input norms and subnormal separations. Empty, zero, unequal-length,
and non-finite inputs have typed errors. Results are rounded, without a certified
error bound; see the [angle contract and derivation][math-angles].
The runnable [`vector_angles` example][example-vector-angles] demonstrates both
APIs, very different input magnitudes, and a subnormal separation.

[math-angles]: https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#unsigned-vector-angles
[guide-lu]: https://docs.rs/la-stack/latest/la_stack/guide/index.html#solving-and-reusing-factors
[guide-ldlt]: https://docs.rs/la-stack/latest/la_stack/guide/ldlt/index.html
[guide-compile-time]: https://docs.rs/la-stack/latest/la_stack/guide/compile_time/index.html
[guide-intervals]: https://docs.rs/la-stack/latest/la_stack/guide/intervals/index.html
[guide-norms]: https://docs.rs/la-stack/latest/la_stack/guide/norms/index.html
[guide-certified]: https://docs.rs/la-stack/latest/la_stack/guide/certified/index.html
[guide-adaptive]: https://docs.rs/la-stack/latest/la_stack/guide/adaptive/index.html

## 🧮 Mathematical basis

`la-stack` operates on finite IEEE 754 binary64 values in small, fixed
dimensions. Its floating-point paths use [LU with partial pivoting][refs-lu],
[LDLT without pivoting][refs-ldlt] for exactly symmetric positive-definite matrices, and closed-form
determinants through D=4. These results remain subject to conditioning and
binary64 rounding. Factorization tolerances control pivot rejection. For an
ill-conditioned system, even a small residual can accompany a large solution
error. Use `solve_exact` with the `exact` feature when you need the exact
solution of the stored values. Rounding that occurred while forming the inputs
cannot be reversed.

For D≤4, direct determinants can be paired with a
[conservative absolute roundoff bound][refs-det-bound] when its range
preconditions hold. [Fixed-vector dot products and direct affine differences][refs-reductions]
can likewise return a paired estimate and certified absolute
roundoff bound without enabling arbitrary-precision dependencies.

Derived binary64 expressions can instead be assembled with `Interval`
subtraction, addition, multiplication, negation, and square. The resulting
`IntervalMatrix<D>` [determinant sign][refs-interval] is certified through D=7 when its enclosure
separates zero; the singleton `[0, 0]` also certifies exact zero. Every other
overlap with zero is explicitly inconclusive. This default-feature surface is
distinct from arbitrary-precision exact arithmetic.

With `features = ["exact"]`, callers can either lift stored binary64 inputs
losslessly or supply [already-exact rational inputs][refs-rational-inputs] for
[exact determinant signs][refs-exact-sign], determinant values, and
[solves][refs-exact-solve]. Exactness over binary64 input starts at the
stored values and cannot recover information rounded away before construction.
See the
[mathematical basis](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md)
for the algorithms, validity boundaries, and supporting references.

## 🎯 Design goals

- ✅ `const fn` where possible (compile-time evaluation of determinants, dot products, etc.)
- ✅ Const-generic storage (no dynamically sized matrix or vector representation)
- ✅ `Copy` types where possible
- ✅ Defined binary64 arithmetic semantics: Rust's `f64::algebraic_*`
  operations are forbidden because their unspecified reassociation, precision,
  and special-value behavior is incompatible with the crate's error bounds,
  non-finite classification, exact fallbacks, and reproducibility contract;
  deliberate `f64::mul_add` remains allowed for its defined single-rounding
  semantics
- ✅ Error-bounded `f64` dot products, affine differences, and determinant
  sign tests (`certified_nonzero_sign`) with optional exact fallback (`det_sign_exact`)
- ✅ Exact determinant values and linear solves via optional arbitrary-precision
  arithmetic (`det_exact`, `solve_exact`, strict/rounded f64 conversions)
- ✅ Explicit algorithms (LU, solve, determinant)
- ✅ Inline, stack-backed storage for core types; optional arbitrary-precision
  exact values allocate as required
- ✅ No runtime dependencies by default (optional features may add deps)
- ✅ Outward-rounded interval expressions and division-free determinant signs
  through D=7, with explicit inconclusive evidence
- ✅ Overflow- and underflow-safe Euclidean vector norms (`norm`)
- ✅ `unsafe` forbidden

See [CHANGELOG.md][changelog]
for release history and
[docs/roadmap.md](https://github.com/acgetchell/la-stack/blob/main/docs/roadmap.md)
for current release planning.

## 🚫 Anti-goals

- Alternate scalar families: `la-stack` deliberately supports finite `f64` and
  optional exact `BigRational` input domains, not `f32`, `f16`, complex, or
  generic scalar APIs
- Bare-metal performance: use [`blas`](https://crates.io/crates/blas) or
  [`lapack`](https://crates.io/crates/lapack) with a native backend selected
  through [`blas-src`](https://crates.io/crates/blas-src),
  [`lapack-src`](https://crates.io/crates/lapack-src), or
  [`openblas-src`](https://crates.io/crates/openblas-src)
- Broad general-purpose linear algebra: use [`nalgebra`](https://crates.io/crates/nalgebra)
- Large matrices/dimensions with parallelism: use [`faer`](https://crates.io/crates/faer)

<a name="documentation-map"></a>

## 🗺️ Documentation Map

- [API guide][api-guide] — worked examples, API selection, storage, and error contracts.
- [Architecture](https://github.com/acgetchell/la-stack/blob/main/docs/code_organization.md) — module, feature, file, and documentation ownership.
- [Benchmarking](https://github.com/acgetchell/la-stack/blob/main/docs/BENCHMARKING.md) — benchmark suites, comparison workflows, and measurement methodology.
- [Coverage](https://github.com/acgetchell/la-stack/blob/main/docs/MEASURING_COVERAGE.md) — local and CI coverage commands and report locations.
- [Mathematical basis](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md) — algorithms, numerical guarantees, and limitations.
- [Performance reports](https://github.com/acgetchell/la-stack/blob/main/docs/performance.md) — release timings, confidence intervals, and measurement provenance.
- [Releasing](https://github.com/acgetchell/la-stack/blob/main/docs/RELEASING.md) — release preparation, validation, and publication.
- [Roadmap](https://github.com/acgetchell/la-stack/blob/main/docs/roadmap.md) — release planning, future directions, and non-goals.
- [Validation records](https://github.com/acgetchell/la-stack/blob/main/docs/validation/README.md) — numerical contracts, evidence, and decisions.

## 📋 Examples

The `examples/` directory contains small, runnable programs:

- **[`column_basis`][example-column-basis]** — select columns of a rectangular matrix and handle partial numerical rank
- **[`const_det_4x4`][example-const-det]** — compile-time 4×4 determinant via `det_direct()`
- **[`det_5x5`][example-det]** — determinant of a 5×5 matrix via LU
- **[`exact_det_3x3`][example-exact-det]** — exact determinant value of a near-singular 3×3 matrix (requires `exact` feature)
- **[`exact_sign_3x3`][example-exact-sign]** — exact determinant sign of a near-singular 3×3 matrix (requires `exact` feature)
- **[`exact_solve_3x3`][example-exact-solve]** — exact solve of a near-singular 3×3 system vs f64 LU (requires `exact` feature)
- **[`interval_solve`][example-interval-solve]** — divide by a zero-free interval, enclose all admitted solutions, and identify when fallback is required
- **[`ldlt_solve_3x3`][example-ldlt-solve]** — solve a 3×3 symmetric positive definite system via LDLT
- **[`polynomial_determinant`][example-polynomial]** — exact cancellation, leading coefficients, and explicit work limits (requires `exact` feature)
- **[`rational_input_5x5`][example-rational-input]** — exact solve and rational dot products for a system that becomes singular as f64 (requires `exact`)
- **[`solve_5x5`][example-solve]** — solve a 5×5 system via LU with partial pivoting
- **[`vector_angles`][example-vector-angles]** — unsigned angles for fixed vectors and borrowed slices, including extreme magnitudes and subnormal separations

[example-column-basis]: https://github.com/acgetchell/la-stack/blob/main/examples/column_basis.rs
[example-const-det]: https://github.com/acgetchell/la-stack/blob/main/examples/const_det_4x4.rs
[example-det]: https://github.com/acgetchell/la-stack/blob/main/examples/det_5x5.rs
[example-exact-det]: https://github.com/acgetchell/la-stack/blob/main/examples/exact_det_3x3.rs
[example-exact-sign]: https://github.com/acgetchell/la-stack/blob/main/examples/exact_sign_3x3.rs
[example-exact-solve]: https://github.com/acgetchell/la-stack/blob/main/examples/exact_solve_3x3.rs
[example-interval-solve]: https://github.com/acgetchell/la-stack/blob/main/examples/interval_solve.rs
[example-ldlt-solve]: https://github.com/acgetchell/la-stack/blob/main/examples/ldlt_solve_3x3.rs
[example-polynomial]: https://github.com/acgetchell/la-stack/blob/main/examples/polynomial_determinant.rs
[example-rational-input]: https://github.com/acgetchell/la-stack/blob/main/examples/rational_input_5x5.rs
[example-solve]: https://github.com/acgetchell/la-stack/blob/main/examples/solve_5x5.rs
[example-vector-angles]: https://github.com/acgetchell/la-stack/blob/main/examples/vector_angles.rs

```bash
just examples
# or individually:
cargo run --locked --example column_basis
cargo run --example const_det_4x4
cargo run --example det_5x5
cargo run --features exact --example exact_det_3x3
cargo run --features exact --example exact_sign_3x3
cargo run --features exact --example exact_solve_3x3
cargo run --locked --example interval_solve
cargo run --example ldlt_solve_3x3
cargo run --locked --features exact --example polynomial_determinant
cargo run --features exact --example rational_input_5x5
cargo run --example solve_5x5
cargo run --locked --example vector_angles
```

## 📈 Benchmarks (vs nalgebra/faer)

<!-- BENCHMARKS:BEGIN -->

![LU solve (factor + solve): median time vs dimension][rrt-performance-link-3]

Complete run: `c71813e122e5fde26d26511b6a57ca21e5a24ed1b03bce2905029cf518ffd29e`.

Trial 1 of this complete run (separate trial; no pooled significance claim).

Selected trial run (CSV/plot identity): `101e290cf103e37c0b9a40481c018b59d7547019cd44245b8dda4f04f6cae94d`. Statistic: median. Unit: ns. Confidence level: 95%.

- la-stack v0.5.4: current phase, v0.5.4 working-tree snapshot based on commit 531f75eb58eb8ac810ad5d89bf1d3e66a301e84e; measured source SHA-256
  50d72eb42299ad56e00e6838b34b10824c560a3eb5ae9c9a05e48859fd3cfe46.
- nalgebra 0.35.0: current phase, v0.5.4 working-tree snapshot based on commit 531f75eb58eb8ac810ad5d89bf1d3e66a301e84e; measured source SHA-256
  50d72eb42299ad56e00e6838b34b10824c560a3eb5ae9c9a05e48859fd3cfe46.
- faer 0.24.4: current phase, v0.5.4 working-tree snapshot based on commit 531f75eb58eb8ac810ad5d89bf1d3e66a301e84e; measured source SHA-256
  50d72eb42299ad56e00e6838b34b10824c560a3eb5ae9c9a05e48859fd3cfe46.

| Dimension | la-stack v0.5.4 | nalgebra 0.35.0 | faer 0.24.4 | Speedup vs nalgebra | Speedup vs faer |
| --- | --- | --- | --- | --- | --- |
| 2 | 2.03568<br>[2.03521, 2.03768] | 4.45772<br>[4.45145, 4.46162] | 127.938<br>[127.501, 128.618] | 2.18979× | 62.8477× |
| 3 | 9.80694<br>[9.78888, 9.82592] | 31.3746<br>[31.2597, 32.2559] | 155.795<br>[155.273, 156.394] | 3.19923× | 15.8862× |
| 4 | 23.0854<br>[23.0361, 23.1269] | 50.005<br>[49.8659, 50.167] | 180.604<br>[180.112, 181.261] | 2.16608× | 7.8233× |
| 5 | 46.8005<br>[46.6284, 46.996] | 71.0579<br>[70.8848, 71.2155] | 248.634<br>[248.008, 249.091] | 1.51832× | 5.31264× |
| 8 | 128.594<br>[128.299, 128.732] | 163.316<br>[163.059, 163.603] | 330.342<br>[329.317, 331.311] | 1.27001× | 2.56887× |
| 16 | 648.762<br>[640.587, 650.581] | 565.132<br>[564.443, 565.645] | 868.305<br>[865.979, 870.438] | 0.871093× | 1.3384× |
| 32 | 2707.39<br>[2698.58, 2714.77] | 2675.44<br>[2668.25, 2681.65] | 2910.33<br>[2906.48, 2915.35] | 0.988201× | 1.07496× |
| 64 | 17915.3<br>[17788.1, 17947.7] | 14234.3<br>[14216, 14273.7] | 12540.4<br>[12526.9, 12563.7] | 0.794533× | 0.69998× |

Intervals are recorded marginal timing intervals; ratios are point estimates, with no ratio intervals or significance claims.
Ratio is numerator time / denominator time; greater than one means less denominator time.

- Speedup vs nalgebra: ratio; numerator = nalgebra 0.35.0; denominator = la-stack v0.5.4.
- Speedup vs faer: ratio; numerator = faer 0.24.4; denominator = la-stack v0.5.4.

Selection coverage:

- la-stack v0.5.4: 8 selected; 0 unavailable rows; 1411 phase cases omitted. Complete evidence is retained independently.
- nalgebra 0.35.0: 8 selected; 0 unavailable rows; 1411 phase cases omitted. Complete evidence is retained independently.
- faer 0.24.4: 8 selected; 0 unavailable rows; 1411 phase cases omitted. Complete evidence is retained independently.
- [Complete run evidence][rrt-performance-link-1]
- [Evidence envelope][rrt-performance-link-2]
- [Selected timings CSV](https://github.com/acgetchell/la-stack/blob/v0.5.4/docs/assets/bench/vs_linalg_lu_solve_median_log.csv)

[rrt-performance-link-1]:
  <https://github.com/acgetchell/la-stack/blob/v0.5.4/docs/performance-runs/runs/c71813e122e5fde26d26511b6a57ca21e5a24ed1b03bce2905029cf518ffd29e/run.json>

[rrt-performance-link-2]:
  <https://github.com/acgetchell/la-stack/blob/v0.5.4/docs/performance-runs/runs/c71813e122e5fde26d26511b6a57ca21e5a24ed1b03bce2905029cf518ffd29e/evidence.json>

[rrt-performance-link-3]:
  <https://raw.githubusercontent.com/acgetchell/la-stack/v0.5.4/docs/assets/bench/vs_linalg_lu_solve_median_log.svg>

<!-- BENCHMARKS:END -->

`lu_solve` factors the matrix and solves for one right-hand side. Lower median
times are better. Where a speedup is shown, it divides the peer median by
the la-stack median. A value above 1× means the recorded la-stack median was
lower. This ratio alone cannot establish statistical significance or
performance across other operations.

Timings count only when the implementation preserves the documented
correctness guarantees and invariants. Performance claims require comparable
before-and-after evidence using the same inputs, configuration, and environment.
This snapshot records the measured source state, available CPU model, operating system, Rust
toolchain, dependency lock and harness digests, Criterion command, and
correctness-gate result in the linked evidence. The publication workflow
requires complete canonical-dimension coverage and publishes the CSV, SVG,
README table, and evidence links together. Original plot-provenance sidecars
remain available as frozen records.

Use the [benchmark guide and suite index](https://github.com/acgetchell/la-stack/blob/main/docs/BENCHMARKING.md#benchmark-suites)
to find an operation, check its inputs and methodology, or reproduce a measurement.
The [full report](https://github.com/acgetchell/la-stack/blob/main/docs/performance.md)
includes the recorded estimates and confidence intervals.
The exact release selection includes rational-input groups for D=2 through D=8,
covering `RationalMatrix::det_sign`, `det`, and `solve` with Criterion point
estimates and confidence intervals. The first release in a benchmark series
reports absolute timings. Cross-release comparisons require matching groups
on both revisions. Historical reports keep their original coverage notes. The benchmark target also provides
`BigRational` Gaussian references for optional diagnostics; those reference
timings are excluded from required release acquisition.

The focused `interval` Criterion suite covers conclusive and inconclusive
relative-coordinate lifted determinant signs at D=4 and the maximum supported
D=7 workload. Run it with `just bench-interval`; fixture validation stays
outside the timed closures.

The focused `linear_form` Criterion suite compares plain and certified dot
products and covers both well-separated and inconclusive dot/affine-difference
filters at D=4. Run it with `just bench-linear-form`; exact small-integer fixture
expectations are validated outside the timed closures.

## 🤝 Contributing

See [CONTRIBUTING.md][contributing]
for prerequisite setup, checks and fixes, tests, security scans, and PR preparation.
Coverage execution belongs in
[Measuring coverage](https://github.com/acgetchell/la-stack/blob/main/docs/MEASURING_COVERAGE.md).

## 📚 Citation

If you use this library in academic work, please cite it using
[CITATION.cff](https://github.com/acgetchell/la-stack/blob/main/CITATION.cff)
(or GitHub's "Cite this repository" feature). Tagged releases are archived on
Zenodo under the
[all-versions concept DOI](https://doi.org/10.5281/zenodo.18158926).

## 🔎 References

For canonical references to the algorithms used by this crate, see
[REFERENCES.md](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md).

## 🤖 AI Agents

AI coding assistants should read
[AGENTS.md](https://github.com/acgetchell/la-stack/blob/main/AGENTS.md)
before proposing or applying changes. See
[CONTRIBUTING.md][contributing]
for the repository's AI-assisted development note.

[contributing]: https://github.com/acgetchell/la-stack/blob/main/CONTRIBUTING.md

## 📜 License

BSD 3-Clause License. See [LICENSE](https://github.com/acgetchell/la-stack/blob/main/LICENSE).

[audit-badge]: https://github.com/acgetchell/la-stack/actions/workflows/audit.yml/badge.svg?branch=main
[api-column-basis]: https://docs.rs/la-stack/latest/la_stack/fn.column_basis.html
[api-polynomial]: https://docs.rs/la-stack/latest/la_stack/fn.polynomial_determinant.html
[api-polynomial-budget]: https://docs.rs/la-stack/latest/la_stack/struct.PolynomialDeterminantBudget.html
[api-sparse-polynomial]: https://docs.rs/la-stack/latest/la_stack/struct.SparsePolynomial.html
[api-rational-dot]: https://docs.rs/la-stack/latest/la_stack/struct.RationalVector.html#method.dot
[api-rational-dot-slice]: https://docs.rs/la-stack/latest/la_stack/fn.rational_dot.html
[audit-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/audit.yml
[ci-badge]: https://github.com/acgetchell/la-stack/actions/workflows/ci.yml/badge.svg?branch=main
[ci-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/ci.yml
[clippy-badge]: https://github.com/acgetchell/la-stack/actions/workflows/rust-clippy.yml/badge.svg?branch=main
[clippy-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/rust-clippy.yml
[codeql-badge]: https://github.com/acgetchell/la-stack/actions/workflows/codeql.yml/badge.svg?branch=main
[codeql-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/codeql.yml
[refs-det-bound]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#absolute-error-bound-for-closed-form-determinants
[refs-exact-sign]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#exact-determinant-sign-adaptive-precision-integer-arithmetic
[refs-exact-solve]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#exact-linear-system-solve-hybrid-bareiss--bigrational
[refs-rational-inputs]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#exact-rational-inputs-and-row-denominator-clearing
[refs-gram]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#gram-matrices-and-geometric-measures
[refs-interval]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#outward-rounded-interval-determinant-sign
[refs-ldlt]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ldlᵀ-factorization-exactly-symmetric-positive-definite-inputs
[refs-lu]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#lu-decomposition-gaussian-elimination-with-partial-pivoting
[refs-reductions]: https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#certified-fixed-vector-reductions
[semgrep-badge]: https://github.com/acgetchell/la-stack/actions/workflows/semgrep-sarif.yml/badge.svg?branch=main
[semgrep-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/semgrep-sarif.yml
[zizmor-badge]: https://github.com/acgetchell/la-stack/actions/workflows/zizmor.yml/badge.svg?branch=main
[zizmor-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/zizmor.yml
