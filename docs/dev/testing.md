# Testing Guidance

Test-design details for [AGENTS.md](../../AGENTS.md). Command selection belongs
in the [contributor validation workflow](../../CONTRIBUTING.md#validation-workflow).

## Contents

- [Scientific coverage](#scientific-coverage)
- [Dimension coverage](#dimension-coverage)
- [Focused execution](#focused-execution)
- [Benchmark evidence](#benchmark-evidence)

## Scientific coverage

- Unit tests cover known values, error paths, and dimension-generic behavior.
- Match exact error variants, typed reasons, origins, locations, and structured
  fields. Never replace an unexpected error with a numeric sentinel or assert
  only `is_err()`.
- Property tests under `tests/proptest_*.rs` verify algebraic invariants such
  as round trips, residuals, and sign agreement, rather than merely checking
  that an operation does not panic.
- Near-singular, large-entry, and Hilbert-style ill-conditioned inputs accompany
  well-conditioned cases in both tests and benchmarks.
- When a public API has a fast filter and an exact fallback for the same
  question, a property test verifies agreement wherever both are defined.

## Dimension coverage

Dimension-generic code must cover D=2 through D=5 whenever possible. Use a macro
that accepts a dimension literal and generates the corresponding tests:

```rust
macro_rules! gen_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<test_foo_ $d d>]() {
                // Call a const-generic helper and assert the result.
            }
        }
    };
}

gen_tests!(2);
gen_tests!(3);
gen_tests!(4);
gen_tests!(5);
```

Keep the macro body thin. Shared setup and assertions belong in readable,
independently testable const-generic helper functions.

Existing patterns include:

- [`src/matrix.rs`](../../src/matrix.rs): `gen_matrix_tests!`.
- [`src/lu.rs`](../../src/lu.rs): `gen_pivoting_solve_and_det_tests!` and
  `gen_tridiagonal_smoke_solve_and_det_tests!`.
- [`src/ldlt.rs`](../../src/ldlt.rs): `gen_ldlt_identity_tests!` and
  `gen_ldlt_diagonal_tests!`.
- [`src/exact/determinant.rs`](../../src/exact/determinant.rs): `gen_exact_identity_tests!`
  and `gen_det_exact_f64_agrees_with_det_direct!`.
- [`src/exact/solve.rs`](../../src/exact/solve.rs): `gen_solve_exact_tests!` and
  `gen_exact_solution_agrees_with_lu!`.

Single-dimension tests are appropriate for inherently dimension-specific known
values or errors requiring a particular layout; they need not be macro-generated.

## Focused execution

Ordinary PR validation runs `just ci`. Release candidates also run `just test-slow` before benchmark acquisition.
The slow suite runs the dimension-parameterized exact-arithmetic and factorization properties with 256 cases per property.
The two commands use complementary nextest filters. Fixed regressions in those binaries and short property checks in other suites still run on PRs.

After [setup](../../CONTRIBUTING.md#getting-started), use `just tools-run --` to select
the managed Cargo and nextest binaries. Choose a unit test by substring or by its full name.

```bash
just tools-run -- cargo nextest run --locked --lib solve_2x2_basic
just tools-run -- cargo nextest run --locked --lib -- --exact lu::tests::solve_2x2_basic
```

Run one integration-test crate with nextest or filter doctests with Cargo.

```bash
just tools-run -- cargo nextest run --locked --test proptest_matrix
just tools-run -- cargo test --locked --doc solve_direct
```

Follow [Documentation guidance](docs.md) for README mirrors, guide examples and feature-dependent doctests.
Finish with the [validation required for the affected surfaces](../../CONTRIBUTING.md#validation-workflow).

## Benchmark evidence

Performance remains subordinate to mathematical correctness, API stability,
composability, and clarity. When those conflict with speed, re-scope the problem
rather than weaken an invariant.

- Use comparable before-and-after measurements from the same representative
  command, inputs, features, and environment. Choose `bench-vs-linalg` for
  nalgebra/faer comparisons or `bench-exact` for exact arithmetic as appropriate.
- Prefer Criterion `bencher.iter` for nanosecond-scale fixed-size kernels so
  the complete public operation is measured symmetrically.
- Use `iter_batched` only when setup is explicitly outside the estimand, its
  exclusion is comparable across implementations, and a same-binary comparison
  shows batching does not materially distort the result.
- Preserve provenance. Point-estimate ratios are descriptive; marginal
  Criterion interval separation is not a paired confidence interval for a change.
- Runs that violate documented invariants are invalid performance evidence.
  Exact Criterion helpers accept only `ValidatedExactInput`; independent oracle
  validation occurs outside timed closures before that type is constructed.

The [Benchmarking guide](../BENCHMARKING.md) owns command matrices, comparison
methodology, input validation, report promotion, and release-artifact provenance.
