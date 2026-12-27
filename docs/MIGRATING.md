# Migrating to a new la-stack release

## Contents

- [v0.5.x to v0.6.x](#v05x-to-v06x)
  - [New in v0.6.1](#new-in-v061)

<a id="v05x-to-v060"></a>

## v0.5.x to v0.6.x

The migration steps in the table apply to both v0.6.0 and v0.6.1.
If you already use v0.6.0, skip to [New in v0.6.1](#new-in-v061).

The default build now includes
`DeterminantSign`, `certified_nonzero_sign()`, and `certified_greater_than()`.

| v0.5.x | v0.6.x |
|---|---|
| `a.det_errbound()?` | Call `a.det_direct_with_errbound()?` and read `absolute_error_bound()` from the estimate when present. Preserve `None` for fallback. |
| `a.solve_exact_f64(b)?` | `a.solve_exact(b)?.try_to_f64()?` requires an exactly representable result. |
| `a.solve_exact_rounded_f64(b)?` | `a.solve_exact(b)?.to_rounded_f64()?` allows rounding. |
| `IntervalOperand` and `VectorOperand` | Use `Operand` for both. The variants remain `Left` and `Right`. |
| `LaError::invalid_tolerance(value)` | Validate with `Tolerance::try_new(value)?` to propagate `LaError::InvalidTolerance` on failure. |
| `LaError::asymmetric(…)` and `LaError::Asymmetric` | Remove the `allowed_abs_diff` argument from calls and the field from match patterns. |

Exact solves still require the `exact` feature. Import `ExactF64Conversion`
from the [prelude][prelude] to use either conversion. If you need both,
[solve once and reuse the result][exact]. Both methods borrow the same
`RationalVector`. The strict conversion requires every component to fit
exactly. The rounded conversion rounds to nearest, ties to even, and reports
overflow as `LaError::Unrepresentable`.

### New in v0.6.1

The minimum supported Rust version (MSRV) rises from **1.100.1** in v0.6.0
to **1.101.0**. Existing v0.6.0 API calls need no changes.

`Matrix::<5>::det()` now tries a [guarded expansion](mathematical_basis.md#guarded-order-five-determinants)
before LU. Successful estimates can differ in their last bits from v0.6.0.
For the previous evaluation order, call `matrix.lu(Tolerance::try_new(0.0)?)?.det()?`.

At D=5, `det_direct()` and `det_direct_with_errbound()` now return
`Ok(Some(...))` for finite results and `LaError::NonFinite` on overflow.
Both methods and `certified_nonzero_sign()` work in constants through D=5.
If you use `Ok(None)` to select a larger
dimension algorithm, the size cutoff moves to D=6. At D=2–4, underflow can
still leave the bound unavailable. With `exact`, `det_sign_exact()` now
tries the floating-point sign filter at D=5 before Bareiss elimination.

For one right-hand side, `a.solve(b)?` replaces
`a.lu(Tolerance::try_new(0.0)?)?.solve(b)?` when you want the library to
choose the algorithm. In v0.6.1 it uses pivoted LU with zero tolerance.
Keep explicit LU for a custom tolerance or repeated solves. Through D=5,
`a.solve_direct(b)` rounds each solution component once and works in a
[`const` initializer](../README.md#-quickstart) with default features.

For borrowed coordinates (`&[f64]`), you can replace a local maximum-magnitude
scan and scaled sum of squares with `norm_factors(coords)?` from the prelude.
Empty and all-zero slices return `None`. For `Some(f)`, use the two
`NormFactors` accessors without forming the full length.

- Compute each unit direction component as `(x / f.scale()) / f.scaled_norm()`.
- For a positive finite radius, estimate the relative length with
  `(f.scale() / radius) * f.scaled_norm()`. Check the
  [range of the intermediate ratio](mathematical_basis.md#scaled-euclidean-vector-norm).
  For example, let `t` be the smallest positive subnormal. With coordinates
  `[t, t]` and radius `2.0`, the first division rounds to zero even though
  the exact relative length `t / √2` rounds to `t`.

See the spherical example in `la_stack::guide::norms`. Keep using
`Vector::norm()` when you need a checked fixed-size length.

[prelude]: https://docs.rs/la-stack/0.6.0/la_stack/prelude/index.html
[exact]: https://docs.rs/la-stack/0.6.0/la_stack/guide/exact/index.html#choosing-an-exact-operation
