# la-stack

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18158926.svg)](https://doi.org/10.5281/zenodo.18158926)
[![Crates.io][crates-badge]][crates-page]
[![Downloads][downloads-badge]][crates-page]
[![License][license-badge]][license-file]
[![Docs.rs][docs-badge]][docs-page]
[![CI][ci-badge]][ci-workflow]
[![codecov][codecov-badge]][codecov-report]
[![Clippy][clippy-badge]][clippy-workflow]
[![CodeQL][codeql-badge]][codeql-workflow]
[![Repository Rule SARIF][semgrep-badge]][semgrep-workflow]
[![Audit dependencies][audit-badge]][audit-workflow]
[![zizmor][zizmor-badge]][zizmor-workflow]

![la-stack](https://raw.githubusercontent.com/acgetchell/la-stack/main/docs/assets/la-stack.jpg)

Fast, stack-allocated linear algebra for fixed dimensions in Rust.

This crate grew from the need to support [`delaunay`](https://crates.io/crates/delaunay) with fast, stack-allocated linear algebra primitives and algorithms
while keeping the API intentionally small and explicit.

## Contents

- [Introduction](#-introduction)
- [Use this crate when](#-use-this-crate-when)
- [Quickstart](#-quickstart)
  - [Migrating from v0.5.x to v0.6.x][migration-06]
- [Scalar and bounded-value types](#-scalar-and-bounded-value-types)
- [API at a glance](#-api-at-a-glance)
- [Features](#-features)
  - [Adaptive determinant filtering (D ≤ 5)](#adaptive-determinant-filtering-d--5)
  - [Certified dot products and affine differences](#certified-dot-products-and-affine-differences)
  - [Compile-time determinants (D ≤ 5)](#compile-time-determinants-d--5)
  - [Compile-time linear solves (D ≤ 5)](#compile-time-linear-solves-d--5)
  - [Exact arithmetic](#exact-arithmetic-exact-feature)
  - [LDLT determinant](#ldlt-determinant)
  - [Linear solve](#linear-solve)
  - [Outward-rounded interval determinants](#outward-rounded-interval-determinants)
  - [Overflow-safe Euclidean norms](#overflow-safe-euclidean-norms)
  - [Unsigned vector angles](#unsigned-vector-angles)
- [Mathematical basis](#-mathematical-basis)
- [Design goals](#-design-goals)
- [Anti-goals](#-anti-goals)
- [Documentation Map](#documentation-map)
- [Examples](#-examples)
- [Benchmarks](#-benchmarks-vs-nalgebrafaer)
  - [Table 1. Runtime solves](#table-1-runtime-solves)
  - [Table 2. Compile-time solves in la-stack](#table-2-compile-time-solves-in-la-stack)
  - [Runtime benchmark methodology](#runtime-benchmark-methodology)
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
  absolute error bound, and a nonzero sign test through D=5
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
- `Matrix::solve()` for one approximate runtime solve using pivoted LU
- `Matrix::solve_direct()` for correctly rounded linear solves through D=5
  at compile time or runtime, with no heap allocation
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

This checkout requires Rust 1.101.0 or newer. The installation examples and
[API reference][api-reference] target the latest published release. On
`main`, see the [changelog][changelog] for changes since that release.

Upgrading from v0.5.x? See the [v0.6.x migration guide][migration-06].

Add this to your `Cargo.toml`:

```toml
[dependencies]
la-stack = "0.6.0"
```

### Solve a 5×5 system at compile time

With default features in v0.6.1 or later, `solve_direct` can solve `Ax = b`
at compile time. All five solution components here are exactly representable.
The constant keeps any `LaError` from constructing the inputs or solving the
system. At runtime, `X?` propagates that error without repeating the solve.

```rust
use la_stack::prelude::*;

const X: Result<Option<Vector<5>>, LaError> = {
    let a = Matrix::try_from_rows([
        [0.0, 2.0, -1.0, 1.0, 3.0],
        [4.0, -1.0, 2.0, 0.0, 1.0],
        [1.0, 3.0, 5.0, -2.0, 0.0],
        [2.0, 0.0, -1.0, 4.0, 1.0],
        [-1.0, 2.0, 0.0, 1.0, 6.0],
    ]);
    let b = Vector::try_new([20.0, 13.0, 14.0, 20.0, 37.0]);
    match (a, b) {
        (Ok(a), Ok(b)) => a.solve_direct(b),
        (Err(err), _) | (_, Err(err)) => Err(err),
    }
};

fn main() -> Result<(), LaError> {
    assert_eq!(X?.map(Vector::into_array), Some([1.0, 2.0, 3.0, 4.0, 5.0]));
    Ok(())
}
```

At runtime, use `a.solve(b)?` for one right-hand side. The
[`solve_5x5` example][example-solve] also shows how to reuse LU factors.

### Feature flags

- `bench`: repository-development gate used only by benchmark targets and
  benchmark-input tests; application crates should not enable it
- `default`: no runtime dependencies. Includes `DeterminantSign`, certified
  nonzero determinant signs and correctly rounded linear solves through D=5,
  vector error bounds, and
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

Run a 5×5 pivoted LU solve with a different matrix and right-hand side.

```bash
cargo run --locked --example solve_5x5
```

[contributor-setup]: https://github.com/acgetchell/la-stack/blob/main/CONTRIBUTING.md#getting-started
[changelog]: https://github.com/acgetchell/la-stack/blob/main/CHANGELOG.md
[migration-06]: https://github.com/acgetchell/la-stack/blob/main/docs/MIGRATING.md#v05x-to-v06x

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
| Certified determinant bounds and nonzero signs through D=5 | [`Matrix::det_direct_with_errbound`][api-det-pair], [`DeterminantWithErrorBound`][api-det-bound] |
| Certified dot and affine-difference estimates | [`ScalarWithErrorBound`][api-scalar-bound] |
| Correctly rounded solutions through D=5, including in constants | [`Matrix::solve_direct`][api-solve-direct] |
| Exact rational dot products for fixed vectors or runtime-length slices¹ | [`RationalVector::dot`][api-rational-dot], [`rational_dot`][api-rational-dot-slice] |
| Exact determinant signs and values, rational solutions and output conversion¹ | [`Matrix::det_sign_exact`][api-det-exact-sign], [`Matrix::solve_exact`][api-solve-exact], [examples][api-exact] |
| Exact sparse polynomial determinants through order eight¹ | [`polynomial_determinant`][api-polynomial], [`SparsePolynomial`][api-sparse-polynomial], [`PolynomialDeterminantBudget`][api-polynomial-budget] |
| Floating-point determinants and reusable factorizations | [`Matrix<D>`][api-matrix], [`Lu<D>`][api-lu], [`Ldlt<D>`][api-ldlt] |
| Gram matrix construction | [`gram_matrix`][api-gram] |
| Interval arithmetic, division, and reciprocals | [`Interval`][api-interval], [`Interval::try_div`][api-interval-division], [`Interval::try_recip`][api-interval-reciprocal] |
| Interval determinant signs | [`IntervalMatrix<D>`][api-interval-matrix] |
| Interval linear solution enclosures | [`IntervalMatrix::solve`][api-interval-solve] |
| One runtime solve or repeated solves with reusable LU factors | [`Matrix::solve`][api-solve] or [`Lu::solve`][api-lu-solve] |
| Provisional rectangular column basis and numerical rank | [`column_basis`][api-column-basis] |
| Runtime selection of a const-generic matrix dimension | [Dimension dispatch examples][api-dispatch] |
| Unsigned vector angles in radians | [`VectorAngle::angle`][api-angle], [`Vector::angle`][api-vector-angle] |
| Vector operations and norms | [`Vector<D>`][api-vector], [`norm_factors` for borrowed slices][guide-norms] |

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
[api-lu-solve]: https://docs.rs/la-stack/latest/la_stack/struct.Lu.html#method.solve
[api-solve]: https://docs.rs/la-stack/latest/la_stack/struct.Matrix.html#method.solve
[api-solve-direct]: https://docs.rs/la-stack/latest/la_stack/struct.Matrix.html#method.solve_direct
[api-solve-exact]: https://docs.rs/la-stack/latest/la_stack/struct.Matrix.html#method.solve_exact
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

### Adaptive determinant filtering (D ≤ 5)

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

`dot_with_errbound()` and `dot_difference_with_errbound()` estimate dot products
and `axis · (left - right)` over the original stored coordinates. Both return
`Ok(Some(certificate))` when they can bound the rounding error. Even with finite
inputs, underflow can prevent certification and produce `Ok(None)`.

On a certificate, `certified_greater_than(Interval::ZERO)` tests strict positivity.
Pass `Interval::point(t)?` for another threshold or an interval enclosing a computed
threshold. The comparison returns `None` when the bounds leave the result undecided.
Use a fallback if the certificate is unavailable or the comparison is inconclusive.
[Worked examples for positivity and affine thresholds][guide-certified].

### Compile-time determinants (D ≤ 5)

Through D=5, `det_direct()`, `det_direct_with_errbound()`, and
`certified_nonzero_sign()` can all run in `const` contexts.
See the [5×5 example][example-det]. At runtime,
`det()` uses those formulas through D=4. At D=5 it tries a guarded
expansion and falls back to zero-tolerance LU when the result is uncertain.
Larger dimensions always use LU. A failed numerical pivot returns `LaError::Singular`.
[Compile-time example and dimension contracts][guide-compile-time].

### Compile-time linear solves (D ≤ 5)

[`Matrix::solve_direct()`][api-solve-direct] uses Cramer's rule without heap
allocation or optional dependencies. It keeps the determinants exact and
rounds each component of the solution for the stored inputs once to the nearest
`f64`, ties to even. A determinant can overflow or underflow in `f64` while
the solution remains finite. Input rounding can still affect ill-conditioned systems.

An exactly singular matrix returns `LaError::Singular` with
`SingularityReason::Exact` and the first missing pivot column. If a component
rounds to infinity, `LaError::Unrepresentable` reports its index and
`UnrepresentableReason::NotFinite`. Only D > 5 returns `Ok(None)`.
[Compile-time examples and error handling][guide-compile-time].

### Exact arithmetic (`"exact"` feature)

Enable `exact` for automatic sign fallback, exact determinant values, and solves.

```toml
[dependencies]
la-stack = { version = "0.6.0", features = ["exact"] }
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

### Linear solve

For one right-hand side, `a.solve(b)?` currently uses pivoted LU with zero
pivot tolerance at every dimension. The result is approximate. A zero
numerical pivot leaves exact singularity undecided. Through D=5, call
`a.solve_direct(b)` explicitly for a correctly rounded result or a constant expression.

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

For a borrowed coordinate slice, `norm_factors(&coords)?` keeps the scale
and scaled norm separate. Use them for a unit direction or relative length
even when the norm overflows. Empty and all-zero slices return `None`.
[Worked examples and range contracts][guide-norms].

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
determinants through D=5. These results remain subject to conditioning and
binary64 rounding. Factorization tolerances control pivot rejection. For an
ill-conditioned system, even a small residual can accompany a large solution
error. Use `solve_exact` with the `exact` feature when you need the exact
solution of the stored values. Rounding that occurred while forming the inputs
cannot be reversed.

For D≤5, direct determinants can be paired with a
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
- [Benchmarking][benchmark-suites] — benchmark suites, comparison workflows, and measurement methodology.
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
- **[`det_5x5`][example-det]** — compile-time 5×5 determinant and certified sign, checked against pivoted LU
- **[`exact_det_3x3`][example-exact-det]** — exact determinant value of a near-singular 3×3 matrix (requires `exact` feature)
- **[`exact_sign_3x3`][example-exact-sign]** — exact determinant sign of a near-singular 3×3 matrix (requires `exact` feature)
- **[`exact_solve_3x3`][example-exact-solve]** — exact solve of a near-singular 3×3 system vs f64 LU (requires `exact` feature)
- **[`interval_solve`][example-interval-solve]** — divide by a zero-free interval, enclose all admitted solutions, and identify when fallback is required
- **[`ldlt_solve_3x3`][example-ldlt-solve]** — solve a 3×3 symmetric positive definite system via LDLT
- **[`polynomial_determinant`][example-polynomial]** — exact cancellation, leading coefficients, and explicit work limits (requires `exact` feature)
- **[`rational_input_5x5`][example-rational-input]** — exact solve and rational dot products for a system that becomes singular as f64 (requires `exact`)
- **[`solve_5x5`][example-solve]** — solve a 5×5 system with `Matrix::solve` and reuse LU factors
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

### Table 1. Runtime solves

<!-- BENCHMARKS:BEGIN -->

![LU solve (factor + solve): median time vs dimension][rrt-performance-link-3]

Run: `c1c1c3e1630bdfbde057b0e4f7495b73ef7c49c43e50b9307ee12ec2062e3c85`. Statistic: median. Unit: ns. Confidence level: 95%.

All three libraries were measured in the current phase of the v0.6.0 run.
In the CSV, `release` and `harness_sha256` describe the run. The `revision` and `source_sha256` fields identify each library’s source.

- The **la-stack v0.6.0** working-tree snapshot is based on commit `76e4e43977dd00bc4c2fd6b6efcf867ee7015da0`.
  The measured source SHA-256 is `525a313cafec8a196eefb36a4b6aacbb7494253875b106880d632a037f08c0cb`.
- **nalgebra 0.35.0** records commit `5f927f6c821d0ced07a0e086e5f37251cab2a8c3` in its package metadata.
  The crate archive SHA-256 is `adc43a60c217b0c6ff46e47f26911015ad8d2e5a8be1af668c67e370d99a4346`.
- **faer 0.24.4** records commit `0539947ffb757a739d7e703a7d2fa0c792a909c1` in its package metadata.
  The crate archive SHA-256 is `5ab6df3dd147fe8d702a288b95bcd8fcc499ab572fc80da6828f60cd4d524d67`.

| Dimension | la-stack v0.6.0 | nalgebra 0.35.0 | faer 0.24.4 |
| --- | --- | --- | --- |
| 2 | 2.03522<br>[2.03489, 2.03605] | 4.52296<br>[4.51785, 4.52771] | 126.184<br>[124.515, 126.88] |
| 3 | 11.0981<br>[11.078, 11.114] | 31.5454<br>[31.4993, 31.6015] | 156.797<br>[155.685, 158.452] |
| 4 | 23.9501<br>[23.9203, 23.962] | 51.0751<br>[50.9445, 51.1916] | 181.408<br>[181.299, 181.715] |
| 5 | 49.026<br>[48.8077, 49.1691] | 72.529<br>[71.9585, 72.945] | 247.596<br>[247.113, 248.013] |
| 8 | 129.071<br>[128.488, 129.87] | 164.244<br>[164.11, 164.591] | 340.574<br>[339.287, 341.338] |
| 16 | 612.798<br>[611.875, 613.799] | 572.915<br>[571.572, 574.501] | 867.493<br>[866.485, 869.395] |
| 32 | 2779.96<br>[2756.71, 2902.68] | 2669.19<br>[2660.59, 2681.52] | 2890.79<br>[2886.63, 2896.35] |
| 64 | 17701.2<br>[17497.2, 17801.8] | 14319.8<br>[14302.9, 14335] | 12635.4<br>[12609.5, 12662.9] |

Brackets show the 95% confidence interval for each median.

The table shows all 24 LU solve measurements across eight dimensions and three libraries.
The complete release benchmark suite contains 1,089 measurements.

- [Complete run evidence][rrt-performance-link-1]
- [Evidence envelope][rrt-performance-link-2]
- [Selected timings CSV](https://github.com/acgetchell/la-stack/blob/v0.6.0/docs/assets/bench/vs_linalg_lu_solve_median_log.csv)

[rrt-performance-link-1]:
  <https://github.com/acgetchell/la-stack/blob/v0.6.0/docs/performance-runs/runs/c1c1c3e1630bdfbde057b0e4f7495b73ef7c49c43e50b9307ee12ec2062e3c85/run.json>

[rrt-performance-link-2]:
  <https://github.com/acgetchell/la-stack/blob/v0.6.0/docs/performance-runs/runs/c1c1c3e1630bdfbde057b0e4f7495b73ef7c49c43e50b9307ee12ec2062e3c85/evidence.json>

[rrt-performance-link-3]:
  <https://raw.githubusercontent.com/acgetchell/la-stack/v0.6.0/docs/assets/bench/vs_linalg_lu_solve_median_log.svg>

<!-- BENCHMARKS:END -->

Table 1 measures one solve with runtime inputs, including factorization.
Lower median times are better. In v0.6.1, `Matrix::solve` uses pivoted LU
at every dimension. In a separate [runtime study][solve-cutoff], pivoted LU
had a lower median than `solve_direct` on all 12 systems tested at D=2–5.
The nalgebra and faer benchmarks also use pivoted LU.

If you know both `A` and `b` at compile time, you can skip the runtime solve.

### Table 2. Compile-time solves in la-stack

Through D=5, call `Matrix::solve_direct` in a `const` initializer as in the
[Quickstart](#-quickstart). The compiler computes the solution. Table 2 shows
the extra compile time and compares two ways to use the answer at runtime,
as a precomputed constant or as a literal array.

| D | Solution | Extra compile time | Use `const` result | Use literal array |
| ---: | --- | ---: | ---: | ---: |
| 2 | `[1, 2]` | 3.91 ms | 0.636 ns | 0.636 ns |
| 3 | `[1, 2, 3]` | 7.21 ms | 0.978 ns | 0.973 ns |
| 4 | `[1, 2, 3, 4]` | 22.6 ms | 1.29 ns | 1.30 ns |
| 5 | `[1, 2, 3, 4, 5]` | 132 ms | 1.70 ns | 1.70 ns |

Medians on an Apple M4 Max with Rust 1.101.0, using the Quickstart matrix
and its leading blocks. Extra compile time is measured against the literal
array with la-stack already built. Runtime measurements include the benchmark
barrier. [Measurement details and samples](https://github.com/acgetchell/la-stack/blob/main/docs/BENCHMARKING.md#compile-time-solves).

### Runtime benchmark methodology

Timings count only when the implementation preserves the documented
correctness guarantees and invariants. Performance claims require comparable
before-and-after evidence using the same inputs, configuration, and environment.
This snapshot records the measured source state, available CPU model, operating system, Rust
toolchain, dependency lock and harness digests, Criterion command, and
correctness-gate result in the linked evidence. The publication workflow
requires complete canonical-dimension coverage and publishes the CSV, SVG,
README table, and evidence links together. Original plot-provenance sidecars
remain available as frozen records.

Use the [benchmark guide and suite index][benchmark-suites]
to find an operation, check its inputs and methodology, or reproduce a measurement.
The [full report](https://github.com/acgetchell/la-stack/blob/main/docs/performance.md)
includes the recorded estimates and confidence intervals.
The exact release selection includes rational-input groups for D=2 through D=8,
covering `RationalMatrix::det_sign`, `det`, and `solve` with Criterion point
estimates and confidence intervals. Each release reports absolute timings
for the current revision. Optional paired diagnostics compare matching groups
under the same toolchain. Historical reports keep their original coverage notes. The benchmark target also provides
`BigRational` Gaussian references for optional diagnostics; those reference
timings are excluded from required release acquisition.

[benchmark-suites]: https://github.com/acgetchell/la-stack/blob/main/docs/BENCHMARKING.md#benchmark-suites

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
[codecov-badge]: https://codecov.io/gh/acgetchell/la-stack/graph/badge.svg?token=4eKXa5QjuZ
[codecov-report]: https://codecov.io/gh/acgetchell/la-stack
[codeql-badge]: https://github.com/acgetchell/la-stack/actions/workflows/codeql.yml/badge.svg?branch=main
[codeql-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/codeql.yml
[crates-badge]: https://badgen.net/crates/v/la-stack
[crates-page]: https://crates.io/crates/la-stack
[docs-badge]: https://docs.rs/la-stack/badge.svg
[docs-page]: https://docs.rs/la-stack
[downloads-badge]: https://badgen.net/crates/d/la-stack
[license-badge]: https://badgen.net/github/license/acgetchell/la-stack
[license-file]: https://github.com/acgetchell/la-stack/blob/main/LICENSE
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
[solve-cutoff]: https://github.com/acgetchell/la-stack/blob/main/docs/archive/performance/studies/solve-cutoff.md
[zizmor-badge]: https://github.com/acgetchell/la-stack/actions/workflows/zizmor.yml/badge.svg?branch=main
[zizmor-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/zizmor.yml
