#![forbid(unsafe_code)]
#![deny(missing_docs)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![cfg_attr(
    not(doc),
    doc = "Small, fixed-dimension linear algebra with checked numerical contracts."
)]
#![cfg_attr(doc, doc = include_str!("../README.md"))]

#[cfg(doc)]
mod readme_doctests {
    //! Executable version of the README quickstart.
    /// ```rust
    /// use la_stack::prelude::*;
    ///
    /// const X: Result<Option<Vector<5>>, LaError> = {
    ///     let a = Matrix::try_from_rows([
    ///         [0.0, 2.0, -1.0, 1.0, 3.0],
    ///         [4.0, -1.0, 2.0, 0.0, 1.0],
    ///         [1.0, 3.0, 5.0, -2.0, 0.0],
    ///         [2.0, 0.0, -1.0, 4.0, 1.0],
    ///         [-1.0, 2.0, 0.0, 1.0, 6.0],
    ///     ]);
    ///     let b = Vector::try_new([20.0, 13.0, 14.0, 20.0, 37.0]);
    ///     match (a, b) {
    ///         (Ok(a), Ok(b)) => a.solve_direct(b),
    ///         (Err(err), _) | (_, Err(err)) => Err(err),
    ///     }
    /// };
    ///
    /// fn main() -> Result<(), LaError> {
    ///     assert_eq!(X?.map(Vector::into_array), Some([1.0, 2.0, 3.0, 4.0, 5.0]));
    ///     Ok(())
    /// }
    /// ```
    fn solve_5x5_example() {}
}

// Documentation-only workflows keep the README overview compact without adding
// a runtime API. Their examples are executed by the default/exact doctest gates.
#[cfg(doc)]
pub mod guide {
    //! Worked examples and contracts for choosing and combining APIs.
    //!
    //! Start with [`prelude`](crate::prelude) for common imports. The crate's
    //! generated reference lists the complete public surface; these examples
    //! demonstrate how the pieces fit together.
    //!
    //! Explore the topic guides for more workflows:
    //!
    //! - [Adaptive determinant filtering](adaptive)
    //! - [Certified dot products and affine differences](certified)
    //! - [Compile-time determinants and solves](compile_time)
    //! - [LDLT determinants and symmetry](ldlt)
    //! - [Outward-rounded interval determinants](intervals)
    //! - [Overflow-safe Euclidean norms](norms)
    //!
    #![cfg_attr(
        feature = "exact",
        doc = "See also [exact arithmetic](mod@exact) (`exact` feature)."
    )]
    #![cfg_attr(
        not(feature = "exact"),
        doc = "Enable `exact` for the exact-arithmetic guide."
    )]
    //!
    //! # Solving and reusing factors
    //!
    //! For one approximate solution, [`Matrix::solve`](crate::Matrix::solve)
    //! uses pivoted LU with zero pivot tolerance in every dimension.
    //! For correct rounding through D = 5, choose
    //! [`Matrix::solve_direct`](crate::Matrix::solve_direct) explicitly.
    //!
    //! [`Matrix::lu`](crate::Matrix::lu) computes a partially pivoted
    //! factorization. Keep the resulting [`Lu`](crate::Lu) to solve multiple
    //! right-hand sides without repeating factorization. This 5×5 system has a
    //! zero leading entry, so the first elimination step requires pivoting.
    //!
    //! ```rust
    //! use la_stack::prelude::*;
    //!
    //! # fn main() -> Result<(), LaError> {
    //! let a = Matrix::<5>::try_from_rows([
    //!     [0.0, 2.0, -1.0, 1.0, 3.0],
    //!     [4.0, -1.0, 2.0, 0.0, 1.0],
    //!     [1.0, 3.0, 5.0, -2.0, 0.0],
    //!     [2.0, 0.0, -1.0, 4.0, 1.0],
    //!     [-1.0, 2.0, 0.0, 1.0, 6.0],
    //! ])?;
    //! let lu = a.lu(DEFAULT_SINGULAR_TOL)?;
    //! let systems = [
    //!     ([20.0, 13.0, 14.0, 20.0, 37.0], [1.0, 2.0, 3.0, 4.0, 5.0]),
    //!     ([5.0, 6.0, 7.0, 6.0, 8.0], [1.0; 5]),
    //! ];
    //! for (rhs, expected) in systems {
    //!     let solution = lu.solve(Vector::try_new(rhs)?)?;
    //!     for (&actual, expected) in solution.as_array().iter().zip(expected) {
    //!         assert!((actual - expected).abs() <= 1e-12);
    //!     }
    //! }
    //! # Ok(())
    //! # }
    //! ```
    //!
    //! The assertions use a tolerance suitable for this known fixture; they do
    //! not establish a general error bound for LU. Factorization tolerances
    //! reject small pivots and are not accuracy guarantees.
    //! [`Ldlt`](crate::Ldlt) offers the same solve/determinant workflow for
    //! exactly symmetric positive-definite input, without pivoting. Approximate
    //! symmetry from [`Matrix::is_symmetric`](crate::Matrix::is_symmetric) or
    //! [`Matrix::first_asymmetry`](crate::Matrix::first_asymmetry) does not prove
    //! the exact symmetry required by [`Matrix::ldlt`](crate::Matrix::ldlt).
    //!
    //! # Gram matrices
    //!
    //! [`gram_matrix`](crate::gram_matrix) accepts `M` vectors of dimension `N`
    //! and returns a `Matrix<M>` of pairwise inner products. Here five vectors
    //! in six dimensions produce a 5×5 matrix. Each dot product is computed once
    //! and mirrored, so the result is bit-for-bit symmetric.
    //!
    //! ```rust
    //! use la_stack::prelude::*;
    //!
    //! # fn main() -> Result<(), LaError> {
    //! let vectors = [
    //!     Vector::try_new([1.0, 1.0, 0.0, 0.0, 0.0, 0.0])?,
    //!     Vector::try_new([0.0, 1.0, 1.0, 0.0, 0.0, 0.0])?,
    //!     Vector::try_new([0.0, 0.0, 1.0, 1.0, 0.0, 0.0])?,
    //!     Vector::try_new([0.0, 0.0, 0.0, 1.0, 1.0, 0.0])?,
    //!     Vector::try_new([0.0, 0.0, 0.0, 0.0, 1.0, 1.0])?,
    //! ];
    //! let gram = gram_matrix(&vectors)?;
    //! assert_eq!(gram.norm_inf()?, 4.0);
    //! assert!(gram.is_symmetric(Tolerance::try_new(0.0)?)?);
    //!
    //! // This fixture's exact Gram matrix is tridiagonal: 2 on the diagonal,
    //! // 1 immediately above/below it. Its 5×5 determinant is 6.
    //! let determinant = gram.ldlt(DEFAULT_SINGULAR_TOL)?.det()?;
    //! assert!((determinant - 6.0).abs() <= 1e-12);
    //! # Ok(())
    //! # }
    //! ```
    //!
    //! Gram construction provides no certified rounding-error bound and does
    //! not prove rank or positive definiteness. The generated function
    //! documentation explains its conditioning and geometric interpretation.
    //!
    //! # Dimension dispatch
    //!
    //! [`try_with_stack_matrix!`](crate::try_with_stack_matrix) selects a
    //! concrete `Matrix<N>` for runtime dimensions 0 through
    //! [`MAX_STACK_MATRIX_DISPATCH_DIM`](crate::MAX_STACK_MATRIX_DISPATCH_DIM)
    //! (7). The closure receives a zero matrix and returns its declared result.
    //!
    //! ```rust
    //! use core::assert_matches;
    //!
    //! use la_stack::prelude::*;
    //!
    //! # fn main() -> Result<(), LaError> {
    //! let requested = 5usize;
    //! let determinant = try_with_stack_matrix!(requested, |mut matrix| -> Result<f64, LaError> {
    //!     for row in 0..requested {
    //!         matrix.set(row, row, 2.0)?;
    //!         if row + 1 < requested {
    //!             matrix.set(row, row + 1, 1.0)?;
    //!             matrix.set(row + 1, row, 1.0)?;
    //!         }
    //!     }
    //!     matrix.det()
    //! })?;
    //! assert!((determinant - 6.0).abs() <= 1e-12);
    //!
    //! let unsupported = try_with_stack_matrix!(8, |matrix| -> Result<f64, LaError> {
    //!     matrix.det()
    //! });
    //! assert_matches!(
    //!     unsupported,
    //!     Err(LaError::UnsupportedDimension { requested: 8, max: 7, .. })
    //! );
    //! # Ok(())
    //! # }
    //! ```
    //!
    //! [`try_with_interval_matrix!`](crate::try_with_interval_matrix) similarly
    //! dispatches dimensions 0 through
    //! [`MAX_INTERVAL_MATRIX_DIM`](crate::MAX_INTERVAL_MATRIX_DIM) (7) to an
    //! [`IntervalMatrix`](crate::IntervalMatrix). These macros are useful when
    //! stable Rust cannot express a derived const dimension such as `D + 1`.
    //! Larger dimensions produce [`LaError::UnsupportedDimension`](crate::LaError::UnsupportedDimension),
    //! converted through `From<LaError>` into the closure's declared error type.
    //! Dispatch preserves const-generic storage; it does not create a dynamically
    //! sized matrix representation or limit dimensions chosen directly at compile time.
    #![cfg_attr(
        feature = "exact",
        doc = "
With `exact`, [`try_with_rational_matrix!`](crate::try_with_rational_matrix)
supports dimensions 0 through [`MAX_RATIONAL_MATRIX_DISPATCH_DIM`](crate::MAX_RATIONAL_MATRIX_DISPATCH_DIM).
See [rational dimension dispatch](exact#rational-dimension-dispatch)."
    )]
    //!
    //! # Storage, access, and errors
    //!
    //! [`Matrix<D>`](crate::Matrix) and [`Vector<D>`](crate::Vector) store
    //! `[[f64; D]; D]` and `[f64; D]` inline. Constructors validate non-finite
    //! inputs, and the types preserve that finite-storage invariant. Factorization
    //! kernels therefore avoid a repeated O(D²) input scan; computed factor
    //! matrices are still checked before becoming observable results.
    //!
    //! [`Matrix::as_rows`](crate::Matrix::as_rows) and
    //! [`Vector::as_array`](crate::Vector::as_array) borrow validated backing
    //! arrays. [`Matrix::into_rows`](crate::Matrix::into_rows) and
    //! [`Vector::into_array`](crate::Vector::into_array) consume the value and
    //! return owned fixed-size arrays.
    //! [`Matrix::get`](crate::Matrix::get) returns `None` for invalid coordinates;
    //! [`Matrix::try_get`](crate::Matrix::try_get) preserves them in a typed error.
    //! [`Matrix::set`](crate::Matrix::set) checks coordinates and finiteness
    //! before mutation. [`Matrix::norm_inf`](crate::Matrix::norm_inf) computes
    //! the maximum absolute row sum.
    //!
    //! [`Vector::dot`](crate::Vector::dot), [`Vector::norm`](crate::Vector::norm),
    //! and [`Vector::norm_squared`](crate::Vector::norm_squared) provide ordinary
    //! vector reductions. [`ScalarWithErrorBound`](crate::ScalarWithErrorBound)
    //! is the opaque result of the certified dot and affine-difference methods;
    //! it exposes the estimate, absolute bound, and outward-rounded endpoints.
    //! [`DeterminantWithErrorBound`](crate::DeterminantWithErrorBound) pairs a
    //! direct determinant with its certified absolute bound. Its
    //! [strict sign test](crate::DeterminantWithErrorBound::certified_nonzero_sign)
    //! can prove a nonzero [`DeterminantSign`](crate::DeterminantSign) with
    //! default features.
    //!
    //! [`Interval`](crate::Interval) stores two finite ordered bounds and supports
    //! point construction, outward-rounded subtraction, addition, multiplication,
    //! division, reciprocal, negation, and square. [`IntervalMatrix`](crate::IntervalMatrix) stores
    //! `[[Interval; D]; D]` inline, encloses linear solutions with row pivoting,
    //! and uses at most 128 stack entries for determinants. [`IntervalDeterminantSign`](crate::IntervalDeterminantSign)
    //! distinguishes positive, negative, exact zero, and inconclusive evidence.
    //!
    //! Parse numerical thresholds through [`Tolerance::try_new`](crate::Tolerance::try_new).
    //! [`LaError`](crate::LaError) and its reason/location enums are non-exhaustive;
    //! use wildcard match arms and `..` for struct-style variants. In particular:
    //!
    //! - [`SingularityReason`](crate::SingularityReason) separates exact singularity
    //!   from numerical rejection, retaining the [`FactorizationKind`](crate::FactorizationKind),
    //!   observed pivot magnitude, and tolerance for the latter.
    //! - [`NonFiniteOrigin`](crate::NonFiniteOrigin), [`NonFiniteLocation`](crate::NonFiniteLocation),
    //!   and [`ArithmeticOperation`](crate::ArithmeticOperation) distinguish invalid
    //!   inputs from computed non-finite values.
    //! - [`LaError::InvertedInterval`](crate::LaError::InvertedInterval) preserves
    //!   rejected finite endpoints; [`LaError::IntervalRangeExhausted`](crate::LaError::IntervalRangeExhausted)
    //!   distinguishes finite-input interval range loss from a non-finite value.
    //! - [`LaError::IntervalZeroDivisor`](crate::LaError::IntervalZeroDivisor) rejects
    //!   division across zero. [`LaError::IntervalSolveInconclusive`](crate::LaError::IntervalSolveInconclusive)
    //!   reports an uncertified pivot without claiming singularity.
    //! - [`InvalidToleranceReason`](crate::InvalidToleranceReason) distinguishes
    //!   negative and non-finite tolerances.
    //! - [`PositiveSemidefiniteViolation`](crate::PositiveSemidefiniteViolation)
    //!   distinguishes a negative LDLT pivot from a zero pivot with nonzero coupling.
    //! - [`PolynomialWork`](crate::PolynomialWork) identifies the exhausted limit in
    //!   [`LaError::PolynomialBudgetExceeded`](crate::LaError::PolynomialBudgetExceeded).
    //! - [`UnrepresentableReason`](crate::UnrepresentableReason) tells callers whether
    //!   a rejected exact value would round to a finite `f64`.

    pub mod ldlt {
        //! LDLT determinants and exact symmetry.
        //!
        //! Compute a determinant for a symmetric positive-definite matrix via LDLT (no
        //! pivoting).
        //!
        //! For these matrices, `LDLᵀ` is a square-root-free Cholesky form. Multiplying each
        //! column of `L` by the square root of the corresponding diagonal entry yields a
        //! Cholesky factor:
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! fn main() -> Result<(), LaError> {
        //!     // This matrix is symmetric positive-definite (A = L*L^T) so LDLT works without pivoting.
        //!     let a = Matrix::<5>::try_from_rows([
        //!         [1.0, 1.0, 0.0, 0.0, 0.0],
        //!         [1.0, 2.0, 1.0, 0.0, 0.0],
        //!         [0.0, 1.0, 2.0, 1.0, 0.0],
        //!         [0.0, 0.0, 1.0, 2.0, 1.0],
        //!         [0.0, 0.0, 0.0, 1.0, 2.0],
        //!     ])?;
        //!
        //!     let ldlt = match a.ldlt(DEFAULT_SINGULAR_TOL) {
        //!         Ok(ldlt) => ldlt,
        //!         Err(err @ LaError::Asymmetric {
        //!             row,
        //!             col,
        //!             upper,
        //!             lower,
        //!             ..
        //!         }) => {
        //!             eprintln!("LDLT mismatch at ({row}, {col}): {upper} vs {lower}");
        //!             return Err(err);
        //!         }
        //!         Err(err) => return Err(err),
        //!     };
        //!
        //!     let det = ldlt.det()?;
        //!     assert!((det - 1.0).abs() <= 1e-12);
        //!
        //!     Ok(())
        //! }
        //! ```
        //!
        //! > ⚠️ **LDLT invariant:** The input matrix must be **exactly symmetric**: every
        //! > mirrored pair must compare equal (`+0.0 == -0.0` is accepted). Asymmetric
        //! > inputs passed to
        //! > [`Matrix::ldlt`](crate::Matrix::ldlt)
        //! > return a typed `LaError::Asymmetric` containing both observed values and the
        //! > location of the first mismatch. The tolerance-based
        //! > [`Matrix::first_asymmetry`](crate::Matrix::first_asymmetry)
        //! > and [`Matrix::is_symmetric`](crate::Matrix::is_symmetric) methods remain useful diagnostics, but do not prove
        //! > the exact precondition required by LDLT. Use `lu()` when exact symmetry or
        //! > positive definiteness is not guaranteed. A negative LDLT diagonal or a zero
        //! > diagonal with nonzero remaining coupling returns
        //! > `LaError::NotPositiveSemidefinite` with a typed
        //! > `PositiveSemidefiniteViolation`. An uncoupled zero or positive pivot
        //! > at or below the caller's tolerance returns `LaError::Singular` with a
        //! > numerical `SingularityReason`. Because these pivots are computed in binary64,
        //! > success is not an exact positive-definiteness certificate for the stored
        //! > matrix.
    }

    pub mod compile_time {
        //! Compile-time determinants, solves and dimension dispatch.
        //!
        //! # Direct solves
        //!
        //! [`Matrix::solve_direct`](crate::Matrix::solve_direct) evaluates
        //! Cramer's rule through D = 5. Dividing two `det_direct()` results
        //! can introduce extra rounding or lose the denominator to underflow.
        //! The solver retains exact determinant sums until final rounding.
        //!
        //! A constant can hold a typed error. Here the second column is twice
        //! the first, so the first missing pivot has zero-based index 1.
        //! The right-hand side is valid even though the matrix is singular.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! const X: Result<Option<Vector<2>>, LaError> =
        //!     match Matrix::try_from_rows([[1.0, 2.0], [2.0, 4.0]]) {
        //!         Ok(a) => a.solve_direct(Vector::zero()),
        //!         Err(err) => Err(err),
        //!     };
        //! assert_eq!(X, Err(LaError::singular_exact(1)));
        //! ```
        //!
        //! [`LaError::Singular`](crate::LaError::Singular) here carries
        //! [`SingularityReason::Exact`](crate::SingularityReason::Exact).
        //! If a solution component rounds to infinity, the solver returns
        //! [`LaError::Unrepresentable`](crate::LaError::Unrepresentable) with
        //! [`UnrepresentableReason::NotFinite`](crate::UnrepresentableReason::NotFinite)
        //! and the first overflowing component's index. Only D > 5 returns
        //! `Ok(None)`. For an approximate runtime solution at any dimension,
        //! [`Matrix::solve`](crate::Matrix::solve) currently uses zero-tolerance LU.
        //!
        //! # Determinants
        //!
        //! [`Matrix::det_direct`](crate::Matrix::det_direct) is a `const fn` with closed
        //! forms for D = 0 through 5. It returns `Ok(Some(det))` for a finite result,
        //! [`LaError::NonFinite`](crate::LaError::NonFinite) for arithmetic overflow,
        //! and `Ok(None)` for D ≥ 6. The empty determinant is `1.0`.
        //!
        //! A constant initializer evaluates the formula at compile time.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! // The compiler evaluates the determinant once.
        //! const DET: Result<Option<f64>, LaError> = match Matrix::<5>::try_from_rows([
        //!     [2.0, 0.0, 0.0, 0.0, 0.0],
        //!     [0.0, 3.0, 0.0, 0.0, 0.0],
        //!     [0.0, 0.0, 5.0, 0.0, 0.0],
        //!     [0.0, 0.0, 0.0, 7.0, 0.0],
        //!     [0.0, 0.0, 0.0, 0.0, 11.0],
        //! ]) {
        //!     Ok(matrix) => matrix.det_direct(),
        //!     Err(err) => Err(err),
        //! };
        //!
        //! fn main() -> Result<(), LaError> {
        //!     assert_eq!(DET?, Some(2310.0));
        //!     Ok(())
        //! }
        //! ```
        //!
        //! [`Matrix::det`](crate::Matrix::det) selects the closed forms for D ≤ 4.
        //! At D = 5 it tries a shared-minor expansion with an internal error bound.
        //! If the guard declines, or D > 5, it uses zero-tolerance LU.
        //! If elimination cannot find a nonzero
        //! pivot, the LU fallback returns [`LaError::Singular`](crate::LaError::Singular).
        //! This numerical failure leaves exact singularity undecided. Use
        //! [`Matrix::lu`](crate::Matrix::lu) to choose a different pivot tolerance.
    }

    pub mod intervals {
        //! Outward-rounded interval expressions, determinant signs, and solutions.
        //!
        //! Use [`Interval`](crate::Interval) while assembling an expression so that
        //! rounding errors are enclosed from the first operation. Start with a
        //! [point](crate::Interval::point) for a stored binary64 value or use
        //! [`try_from_subtraction`](crate::Interval::try_from_subtraction) for a
        //! difference. [`IntervalMatrix::det_sign`](crate::IntervalMatrix::det_sign)
        //! classifies the determinant enclosure through D = 7 without dividing by pivots.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! fn main() -> Result<(), LaError> {
        //!     // Relative coordinates and the lifted norm retain their construction error.
        //!     let x = Interval::try_from_subtraction(0.1, 0.0)?;
        //!     let y = Interval::try_from_subtraction(0.1, 0.0)?;
        //!     let z = Interval::try_from_subtraction(0.1, 0.0)?;
        //!     let lifted = x
        //!         .try_square()?
        //!         .try_add(&y.try_square()?)?
        //!         .try_add(&z.try_square()?)?;
        //!
        //!     let matrix = IntervalMatrix::<4>::from_rows([
        //!         [Interval::ONE, Interval::ZERO, Interval::ZERO, Interval::ONE],
        //!         [Interval::ZERO, Interval::ONE, Interval::ZERO, Interval::ONE],
        //!         [Interval::ZERO, Interval::ZERO, Interval::ONE, Interval::ONE],
        //!         [x, y, z, lifted],
        //!     ]);
        //!     assert_eq!(
        //!         matrix.det_sign()?,
        //!         IntervalDeterminantSign::Negative,
        //!     );
        //!     Ok(())
        //! }
        //! ```
        //!
        //! Every successful interval keeps finite ordered endpoints. Subnormal bounds are
        //! preserved, both signed zeros are treated as real zero and canonicalized to
        //! `+0.0`, and underflowed nonzero products widen toward the least subnormal value.
        //! When no finite enclosure exists, [`LaError::IntervalRangeExhausted`](crate::LaError::IntervalRangeExhausted)
        //! identifies the failed [operation](crate::ArithmeticOperation).
        //!
        //! [`IntervalDeterminantSign`](crate::IntervalDeterminantSign) distinguishes
        //! three proven signs from inconclusive evidence. If the enclosure contains
        //! both zero and a nonzero value, singularity remains undecided. For an
        //! exact fallback, reconstruct the original expression with `RationalMatrix`
        //! and call `det_sign` (requires `exact`). Lifting a finished matrix with
        //! [`IntervalMatrix::from_matrix`](crate::IntervalMatrix::from_matrix)
        //! cannot recover earlier rounding.
        //!
        //! [`Interval::try_recip`](crate::Interval::try_recip) and
        //! [`Interval::try_div`](crate::Interval::try_div) require a divisor excluding
        //! zero. Otherwise, `LaError::IntervalZeroDivisor` identifies the operation
        //! and preserves both divisor endpoints. Direct division can enclose
        //! tiny/tiny even when a reciprocal intermediate would overflow.
        //!
        //! [`IntervalMatrix::solve`](crate::IntervalMatrix::solve) takes a borrowed
        //! `[Interval; D]` RHS. Every successful component encloses the corresponding
        //! exact-real solution for **every** matrix and RHS admitted by the intervals;
        //! success also certifies that every admitted matrix is nonsingular. The
        //! Gaussian elimination uses outward arithmetic throughout, choosing each
        //! pivot by its minimum distance from zero. Width and ill-conditioning can
        //! make this test inconclusive even for invertible point matrices. All const
        //! dimensions are supported with O(D²) stack storage; D=0 returns `[]`.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! fn main() -> Result<(), LaError> {
        //!     let matrix = IntervalMatrix::try_from_point_rows([[3.0, 1.0], [1.0, 2.0]])?;
        //!     let rhs = [Interval::try_new(3.9, 4.1)?, Interval::point(3.0)?];
        //!     // A consumer may map these two failures to its exhaustive fallback.
        //!     let enclosure = match matrix.solve(&rhs) {
        //!         Ok(bounds) => Some(bounds),
        //!         Err(LaError::IntervalSolveInconclusive { .. }
        //!             | LaError::IntervalRangeExhausted { .. }) => None,
        //!         Err(error) => return Err(error),
        //!     };
        //!     assert!(enclosure.is_some_and(|bounds|
        //!         bounds[0].contains(1.0) && bounds[1].contains(1.0)));
        //!     Ok(())
        //! }
        //! ```
        //!
        //! [`LaError::IntervalSolveInconclusive`](crate::LaError::IntervalSolveInconclusive) never proves singularity, including a final
        //! pivot of `[0, 0]`. Finite-range exhaustion also leaves the solve uncertified.
        //! Invalid raw endpoints are rejected by constructors. Geometry-specific
        //! equation assembly, radius calculations, coordinate boxes, and broad-phase
        //! fallback policy remain the consumer's responsibility.
    }

    pub mod norms {
        //! Overflow-safe Euclidean norms and squared norms.
        //!
        //! [`Vector::norm`](crate::Vector::norm) computes the Euclidean norm with a deterministic scaled
        //! sum-of-squares recurrence, so large or subnormal finite coordinates do not fail
        //! merely because their raw squares overflow or underflow. It returns positive zero
        //! for empty and all-zero vectors and reports [`LaError::NonFinite`](crate::LaError::NonFinite) with
        //! [`ArithmeticOperation::VectorNorm`](crate::ArithmeticOperation::VectorNorm) only when the exact norm rounds to infinity.
        //! Near the upper range, a fixed-size stack accumulator sums squares exactly and
        //! compares squared rounding midpoints to prevent false or hidden overflow. This
        //! fallback needs no optional dependencies. The general binary64 result remains
        //! approximate and has no certified error bound.
        //!
        //! [`Vector::norm_squared`](crate::Vector::norm_squared) remains the direct left-to-right FMA sum of squares for
        //! callers that need the squared norm. Its distinct contract deliberately reports
        //! overflow when that square is not finite, even when `norm()` can return a finite
        //! norm.
        //!
        //! # Large and subnormal coordinates
        //!
        //! ```rust
        //! use core::assert_matches;
        //!
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! let large = Vector::<5>::try_new([3e200, 4e200, 0.0, 0.0, 0.0])?;
        //! assert!((large.norm()? / 1e200 - 5.0).abs() <= 1e-12);
        //! assert_matches!(
        //!     large.norm_squared(),
        //!     Err(LaError::NonFinite {
        //!         origin: NonFiniteOrigin::Computation {
        //!             operation: ArithmeticOperation::VectorSquaredNorm, ..
        //!         },
        //!         location: NonFiniteLocation::Step { index: 0, .. },
        //!         ..
        //!     })
        //! );
        //!
        //! let tiny = f64::from_bits(16);
        //! let small = Vector::<5>::try_new([3.0 * tiny, 4.0 * tiny, 0.0, 0.0, 0.0])?;
        //! assert_eq!(small.norm()?, 5.0 * tiny);
        //! assert_eq!(small.norm_squared()?, 0.0); // The raw squares underflow.
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! The large-vector assertion uses a tolerance for this fixture, not a certified
        //! error bound. The small vector shows why taking the square root of
        //! `norm_squared()` can lose a representable nonzero norm.
        //!
        //! # Migrating spherical coordinates
        //!
        //! Replace a local maximum-magnitude scan and scaled sum of squares with
        //! [`norm_factors`](crate::norm_factors). A sphere's `D + 1` ambient coordinates
        //! can stay in a borrowed slice. Keep the scale separate to avoid overflowing
        //! the length here or rounding a subnormal length before division.
        //!
        //! ```rust
        //! use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! let coords: &[f64] = &[f64::MAX, f64::MAX];
        //! let radius = f64::MAX;
        //! let factors = norm_factors(coords)?;
        //!
        //! // A zero length gives a zero ratio, but has no direction to project.
        //! let ratio = factors.map_or(0.0, |f| (f.scale() / radius) * f.scaled_norm());
        //! assert!((ratio - SQRT_2).abs() <= f64::EPSILON);
        //! if let Some(f) = factors {
        //!     for &x in coords {
        //!         let unit = (x / f.scale()) / f.scaled_norm();
        //!         assert!((unit - FRAC_1_SQRT_2).abs() <= f64::EPSILON);
        //!         let projected = unit * radius;
        //!         assert!(projected.is_finite());
        //!     }
        //! }
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! The caller validates a positive finite radius, handles a missing direction,
        //! and checks output range before mutating coordinates. Ratios can still
        //! overflow or underflow, including at the first division.
    }

    pub mod certified {
        //! Certified dot products and affine differences.
        //!
        //! [`Vector::dot_with_errbound`](crate::Vector::dot_with_errbound) evaluates the same left-to-right FMA tree as
        //! [`Vector::dot`](crate::Vector::dot) and returns its estimate together with a certified absolute
        //! roundoff bound. [`Vector::dot_difference_with_errbound`](crate::Vector::dot_difference_with_errbound) directly evaluates
        //!
        //! ```text
        //! Σᵢ axis[i] × (left[i] - right[i])
        //! ```
        //!
        //! as two FMAs per coordinate. It does not first round `left - right` into a new
        //! `Vector`, so the certificate covers the intended expression over the original
        //! stored binary64 coordinates.
        //!
        //! [`ScalarWithErrorBound::certified_greater_than`](crate::ScalarWithErrorBound::certified_greater_than)
        //! compares the outward-rounded bounds with a threshold. Use
        //! [`Interval::point`](crate::Interval::point) for a stored value or pass
        //! an interval enclosing a computed threshold.
        //!
        //! # A strict positivity test
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! let axis = Vector::<5>::try_new([2.0, -1.0, 3.0, 1.0, -2.0])?;
        //! let point = Vector::<5>::try_new([4.0, 1.0, 2.0, 3.0, 1.0])?;
        //! let positive = axis.dot_with_errbound(&point)?
        //!     .and_then(|value| value.certified_greater_than(Interval::ZERO));
        //! assert_eq!(positive, Some(true));
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! # An affine threshold test
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! let axis = Vector::<2>::try_new([2.0, -1.0])?;
        //! let left = Vector::<2>::try_new([4.0, 1.0])?;
        //! let right = Vector::<2>::try_new([1.0, 3.0])?;
        //! let threshold = Interval::point(1.0)?;
        //! let separated = axis.dot_difference_with_errbound(&left, &right)?
        //!     .and_then(|value| value.certified_greater_than(threshold));
        //! assert_eq!(separated, Some(true));
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! `Some(false)` proves the result is at most the threshold, including
        //! equality. [`Option::and_then`] combines two reasons for `None`. The
        //! reduction can lack a certificate, or the available bounds can leave
        //! the comparison undecided.
        //!
        //! For an exact fallback, reconstruct both sides of the comparison from
        //! the original inputs using `BigRational` (with the `exact` feature) or
        //! another exact backend. Recompute the dot product or affine expression
        //! and any computed threshold. If the threshold is a stored binary64
        //! value, convert that value exactly. For example, `1 > 1 - 2^-54` is
        //! true, but rounding the threshold to binary64 first gives `1 > 1`.
        //!
        //! [`LaError::NonFinite`](crate::LaError::NonFinite) reports overflow of
        //! the FMA estimate. The certified bounds describe roundoff in a fixed
        //! arithmetic tree independently of user-selected numerical tolerances.
    }

    pub mod adaptive {
        //! Certify a nonzero determinant sign using the default features.
        //!
        //! [`Matrix::det_direct_with_errbound`](crate::Matrix::det_direct_with_errbound)
        //! returns the estimate and bound together. Distinguish three outcomes before
        //! deciding whether to use exact arithmetic.
        //!
        //! - `Ok(Some(pair))` gives an estimate and a certified bound. The
        //!   [strict sign test](crate::DeterminantWithErrorBound::certified_nonzero_sign)
        //!   returns a positive or negative [`DeterminantSign`](crate::DeterminantSign)
        //!   only when `|estimate| > bound`. Otherwise it returns `None`, even
        //!   when the matrix is nonsingular.
        //! - `Ok(None)` means no pair is available. The dimension exceeds five
        //!   or gradual underflow could invalidate the bound at D = 2–4.
        //! - [`LaError::NonFinite`](crate::LaError::NonFinite) reports overflow
        //!   while computing the determinant or bound.
        //!
        //! When both kinds of `None` call for the same fallback, combine them
        //! with [`Option::and_then`]. The `?` still propagates arithmetic errors.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! let filter = DeterminantWithErrorBound::certified_nonzero_sign;
        //! let identity = Matrix::<5>::identity();
        //! let sign = identity.det_direct_with_errbound()?.and_then(filter);
        //! assert_eq!(sign, Some(DeterminantSign::Positive));
        //!
        //! // The determinant is exactly ε, but the estimate is inside its bound.
        //! let near = Matrix::try_from_rows([[1.0, 1.0], [1.0, 1.0 + f64::EPSILON]])?;
        //! let pair = near.det_direct_with_errbound()?;
        //! assert!(pair.is_some());
        //! assert_eq!(pair.and_then(filter), None);
        //!
        //! // In six dimensions the direct formula itself is unavailable.
        //! let larger = Matrix::<6>::identity();
        //! assert_eq!(larger.det_direct_with_errbound()?, None);
        //! # Ok(())
        //! # }
        //! ```
        //!
        #![cfg_attr(
            feature = "exact",
            doc = "[`Matrix::det_sign_exact`](crate::Matrix::det_sign_exact) handles filtering
and exact fallback. See the [adaptive example](crate::guide::exact#adaptive-determinant-filtering)
for positive, singular, and overflowing filter cases."
        )]
        #![cfg_attr(
            not(feature = "exact"),
            doc = "Enable `exact` to use `Matrix::det_sign_exact` for filtering and exact fallback.
See the [adaptive example](https://docs.rs/la-stack/latest/la_stack/guide/exact/index.html#adaptive-determinant-filtering)."
        )]
        //!
        //! If you only need the bound, use [`Option::map`] with
        //! [`absolute_error_bound`](crate::DeterminantWithErrorBound::absolute_error_bound).
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! let a = Matrix::try_from_rows([
        //!     [1.0, 2.0, 3.0],
        //!     [4.0, 5.0, 6.0],
        //!     [7.0, 8.0, 9.0],
        //! ])?;
        //! let bound = a.det_direct_with_errbound()?
        //!     .map(DeterminantWithErrorBound::absolute_error_bound);
        //! assert!(bound.is_some_and(|b| (0.0..1.0e-12).contains(&b)));
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! The coefficients [`ERR_COEFF_2`](crate::ERR_COEFF_2),
        //! [`ERR_COEFF_3`](crate::ERR_COEFF_3), and [`ERR_COEFF_4`](crate::ERR_COEFF_4)
        //! are fixed by dimension. Import them explicitly from the crate root
        //! when implementing a custom bound at D = 2–4. At D = 5 use the
        //! returned bound, which accounts for the expansion's scale or the
        //! final rounding after exact summation. The
        //! [mathematical basis](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#determinants-and-certified-sign-filtering)
        //! explains their derivation and range preconditions.
    }

    #[cfg(feature = "exact")]
    #[cfg_attr(docsrs, doc(cfg(feature = "exact")))]
    pub mod exact {
        //! Exact arithmetic over stored binary64 and rational inputs.
        //!
        //! Enable the `exact` Cargo feature for arbitrary-precision arithmetic with
        //! [`BigInt`](crate::BigInt) and [`BigRational`](crate::BigRational).
        //! See the [`exact` dependency example](crate#exact-arithmetic-exact-feature) for Cargo configuration.
        //! The default build has no runtime dependencies.
        //!
        //! For polynomial entries, [`polynomial_determinant`](crate::polynomial_determinant)
        //! combines [`SparsePolynomial`](crate::SparsePolynomial) terms under an explicit
        //! [work budget](crate::PolynomialDeterminantBudget).
        //!
        //! For numerical matrices, choose the input type based on the source data.
        //!
        //! - [`Matrix`](crate::Matrix) methods treat each stored binary64 entry as
        //!   its exact rational value, including the [`Vector`](crate::Vector)
        //!   passed to [`solve_exact`](crate::Matrix::solve_exact). They cannot
        //!   recover information lost before construction.
        //! - [`RationalMatrix`](crate::RationalMatrix) and [`RationalVector`](crate::RationalVector)
        //!   accept [`BigRational`](crate::BigRational) entries. They preserve derived
        //!   differences, squared norms, affine coefficients, and other rational
        //!   expressions without an intermediate `f64` conversion.
        //!
        //! # Exact reductions and provisional column selection
        //!
        //! [`RationalVector::dot`](crate::RationalVector::dot) borrows validated
        //! fixed-size operands. [`rational_dot`](crate::rational_dot) checks
        //! runtime slice lengths and denominators, including objective vectors
        //! longer than the eight-row rational matrix dispatch limit. Both return
        //! canonical exact rationals; arbitrary-precision intermediates allocate.
        //!
        //! [`column_basis`](fn@crate::column_basis) supplies a provisional numerical
        //! selection with an explicit absolute tolerance. For example, six
        //! shared vertices in 6D give six affine equations with seven columns.
        //! This example extracts and solves the selected minor exactly to build
        //! an affine normal with free coordinate 5 fixed at one:
        //!
        //! ```
        //! use std::array::from_fn;
        //! use la_stack::prelude::*;
        //! # fn main() -> Result<(), LaError> {
        //! let rows: [[f64; 7]; 6] = from_fn(|r| from_fn(|c| {
        //!     f64::from(c == 6 || (r > 0 && c == r - 1))
        //! }));
        //! let basis = column_basis(&rows, Tolerance::try_new(1e-12)?)?;
        //! assert_eq!(basis.columns(), &[0, 1, 2, 3, 4, 6]);
        //! let selected = Matrix::<6>::try_from_rows(from_fn(|r| {
        //!     from_fn(|c| rows[r][basis.columns()[c]])
        //! }))?;
        //! let rhs = Vector::try_new(rows.map(|row| -row[5]))?;
        //! let coefficients = selected.solve_exact(rhs)?;
        //! assert_eq!(coefficients, RationalVector::<6>::zero());
        //! // The resulting affine form is x[5]; it vanishes on every shared vertex.
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! General callers must check `basis.rank()` before extracting a square
        //! minor. Numerical rank rejection is inconclusive; successful selection
        //! still requires exact certification before any geometric conclusion.
        //!
        //! # Choosing an exact operation
        //!
        //! **Determinants**
        //!
        //! - [`det_exact`](crate::Matrix::det_exact) — returns the exact determinant as a `BigRational`
        //! - [`det_exact_f64`](crate::Matrix::det_exact_f64) — returns the exact determinant as `f64` only when
        //!   it is exactly representable (or `LaError::Unrepresentable` otherwise)
        //! - [`det_exact_rounded_f64`](crate::Matrix::det_exact_rounded_f64) — returns the exact determinant rounded to a
        //!   finite `f64` using IEEE 754 round-to-nearest, ties-to-even
        //! - [`det_sign_exact`](crate::Matrix::det_sign_exact) — infallibly returns the provably correct
        //!   [`DeterminantSign`](crate::DeterminantSign) variant (`Negative`, `Zero`, or `Positive`)
        //!
        //! **Linear systems**
        //!
        //! [`Matrix::solve_exact`](crate::Matrix::solve_exact) returns the exact
        //! [`RationalVector`](crate::RationalVector) for the stored system.
        //! Convert that solution with [`ExactF64Conversion`](crate::ExactF64Conversion)
        //! from the prelude. Both methods borrow the solution, so switching
        //! conversion policies never repeats elimination.
        //!
        //! - [`try_to_f64()`](crate::ExactF64Conversion::try_to_f64) returns a
        //!   [`Vector`](crate::Vector) only if every component fits exactly.
        //! - [`to_rounded_f64()`](crate::ExactF64Conversion::to_rounded_f64)
        //!   uses round-to-nearest, ties-to-even for each component
        //!   and reports overflow at the first component that rounds to infinity.
        //!
        //! **Rational inputs**
        //!
        //! - [`RationalMatrix::det_sign`](crate::RationalMatrix::det_sign) — returns the exact sign without constructing
        //!   a rational determinant
        //! - [`RationalMatrix::det`](crate::RationalMatrix::det) — returns the exact `BigRational` determinant
        //! - [`RationalMatrix::solve`](crate::RationalMatrix::solve) — returns a `RationalVector<D>` exact
        //!   solution
        //! - [`try_with_rational_matrix!`](crate::try_with_rational_matrix!) — dispatches a runtime-selected dimension
        //!   through D=8 to a const-generic rational matrix on stable Rust
        //!
        //! The `Matrix::det_exact*` methods return
        //! [`LaError::DeterminantScaleOverflow`](crate::LaError::DeterminantScaleOverflow)
        //! if the aggregate power-of-two scale exceeds the exponent representation.
        //! The error records the sum of row scale exponents, the minimum exponent
        //! among non-zero entries, and the matrix dimension.
        //! [`RationalMatrix::det`](crate::RationalMatrix::det) is infallible because
        //! it clears rational row denominators without this exponent conversion.
        //! Exact solves in both input domains return [`LaError::Singular`](crate::LaError::Singular)
        //! with [`SingularityReason::Exact`](crate::SingularityReason::Exact) for
        //! an exactly singular matrix.
        //!
        //! A strict conversion reports [`RequiresRounding`](crate::UnrepresentableReason::RequiresRounding)
        //! if the rejected value would round to a finite `f64`. Both conversion
        //! policies report [`NotFinite`](crate::UnrepresentableReason::NotFinite)
        //! when nearest-even rounding cannot produce a finite result.
        //!
        //! # Preserving rational inputs
        //!
        //! The following 5×5 system has exact determinant 2^-60. Its exact rational inputs
        //! therefore produce a unique solution through the general Bareiss path. Supplying
        //! the same coefficients as `f64` inputs loses the `2^-60` perturbation at `1.0`,
        //! making the leading rows identical and the binary64 system singular.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! fn main() -> Result<(), LaError> {
        //!     // This is far below one binary64 ULP at 1.0, so 1.0 + 2^-60 rounds to 1.0.
        //!     let epsilon = BigRational::new(1.into(), (1_u64 << 60).into());
        //!
        //!     // The leading block is [[1, 1], [1, 1 + 2^-60]]. The remaining diagonal
        //!     // extends the example to D=5, where the general Bareiss path is used.
        //!     let matrix = RationalMatrix::<5>::try_from_fn(|row, col| match (row, col) {
        //!         (1, 1) => BigRational::ONE + &epsilon,
        //!         (0, 1) | (1, 0) => BigRational::ONE,
        //!         _ if row == col => BigRational::ONE,
        //!         _ => BigRational::ZERO,
        //!     })?;
        //!     let determinant = matrix.det();
        //!     assert_eq!(determinant, epsilon);
        //!     assert!(determinant.is_positive());
        //!
        //!     let rhs = RationalVector::try_new([
        //!         BigRational::ZERO,
        //!         -&epsilon,
        //!         BigRational::from_integer(2.into()),
        //!         BigRational::from_integer(3.into()),
        //!         BigRational::from_integer(4.into()),
        //!     ])?;
        //!     let exact_solution = matrix.solve(&rhs)?;
        //!     assert_eq!(
        //!         exact_solution.as_array(),
        //!         &[
        //!             BigRational::from_integer(1.into()),
        //!             BigRational::from_integer((-1).into()),
        //!             BigRational::from_integer(2.into()),
        //!             BigRational::from_integer(3.into()),
        //!             BigRational::from_integer(4.into()),
        //!         ]
        //!     );
        //!
        //!     // Supplying the same coefficients as f64 inputs destroys the perturbation
        //!     // and makes the matrix singular, even though the exact solution is integral.
        //!     let epsilon_f64 = epsilon.try_to_f64()?;
        //!     assert_eq!((1.0 + epsilon_f64).to_bits(), 1.0_f64.to_bits());
        //!     let f64_matrix = Matrix::<5>::try_from_rows([
        //!         [1.0, 1.0, 0.0, 0.0, 0.0],
        //!         [1.0, 1.0 + epsilon_f64, 0.0, 0.0, 0.0],
        //!         [0.0, 0.0, 1.0, 0.0, 0.0],
        //!         [0.0, 0.0, 0.0, 1.0, 0.0],
        //!         [0.0, 0.0, 0.0, 0.0, 1.0],
        //!     ])?;
        //!     // Factorization fails before a right-hand side can be solved.
        //!     assert_eq!(
        //!         f64_matrix.lu(DEFAULT_SINGULAR_TOL),
        //!         Err(LaError::singular_numerical(
        //!             1, FactorizationKind::Lu, 0.0, DEFAULT_SINGULAR_TOL.get(),
        //!         )),
        //!     );
        //!     Ok(())
        //! }
        //! ```
        //!
        //! # Stored binary64 inputs and output conversion
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! fn main() -> Result<(), LaError> {
        //!     // Exact determinant
        //!     let m = Matrix::<3>::try_from_rows([
        //!         [1.0, 2.0, 3.0],
        //!         [4.0, 5.0, 6.0],
        //!         [7.0, 8.0, 9.0],
        //!     ])?;
        //!     let det = m.det_exact()?;
        //!     assert_eq!(det, BigRational::ZERO);
        //!     let det_f64 = det.try_to_f64()?;
        //!     assert_eq!(det_f64, 0.0);
        //!
        //!     // If strict exact-to-f64 conversion would require rounding, opt in
        //!     // explicitly with the rounded API.
        //!     let inexact = Matrix::<2>::try_from_rows([
        //!         [1.0 + f64::EPSILON, 0.0],
        //!         [0.0, 1.0 - f64::EPSILON],
        //!     ])?;
        //!     let exact_det = inexact.det_exact()?;
        //!     let rounded_det = match exact_det.try_to_f64() {
        //!         Ok(det) => det,
        //!         Err(err) if err.requires_rounding() => exact_det.to_rounded_f64()?,
        //!         Err(err) => return Err(err),
        //!     };
        //!     assert_eq!(rounded_det.to_bits(), 1.0f64.to_bits());
        //!
        //!     // If the exact determinant cannot fit in f64, keep the BigRational value.
        //!     let big = f64::MAX / 2.0;
        //!     let huge = Matrix::<3>::try_from_rows([
        //!         [0.0, 0.0, 1.0],
        //!         [big, 0.0, 1.0],
        //!         [0.0, big, 1.0],
        //!     ])?;
        //!     let huge_det = huge.det_exact()?;
        //!     assert_eq!(
        //!         huge_det.try_to_f64(),
        //!         Err(LaError::unrepresentable(None, UnrepresentableReason::NotFinite))
        //!     );
        //!     println!("exact determinant = {huge_det}");
        //!
        //!     // Exact linear system solve
        //!     let a = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
        //!     let b = Vector::<2>::try_new([5.0, 11.0])?;
        //!     let x = a.solve_exact(b)?.try_to_f64()?.into_array();
        //!     assert_eq!(x, [1.0, 2.0]);
        //!
        //!     Ok(())
        //! }
        //! ```
        //!
        //! Import the [prelude](crate::prelude) to construct exact values with
        //! [`FromPrimitive`](crate::FromPrimitive) and inspect their signs with
        //! [`Signed`](crate::Signed). Use [`ExactF64Conversion`](crate::ExactF64Conversion)
        //! for checked binary64 output. The raw [`ToPrimitive`](crate::ToPrimitive)
        //! conversion does not enforce the crate's strict conversion contract.
        //! [`DeterminantSign::as_i8`](crate::DeterminantSign::as_i8) maps the sign
        //! to −1, 0, or +1 for callers that need an integer.
        //!
        //! # A five-dimensional rational solve
        //!
        //! ```rust
        //! use core::assert_matches;
        //!
        //! use la_stack::prelude::*;
        //!
        //! # fn main() -> Result<(), LaError> {
        //! // A tridiagonal exact matrix with determinant 6.
        //! let matrix = RationalMatrix::<5>::try_from_fn(|row, col| {
        //!     BigRational::from_integer(if row == col {
        //!         2.into()
        //!     } else if row.abs_diff(col) == 1 {
        //!         1.into()
        //!     } else {
        //!         0.into()
        //!     })
        //! })?;
        //! let numerators = [4, 8, 12, 16, 14];
        //! let rhs = RationalVector::try_from_fn(|row| {
        //!     BigRational::new(numerators[row].into(), 3.into())
        //! })?;
        //! let solution = matrix.solve(&rhs)?;
        //! let expected = [1, 2, 3, 4, 5].map(|n| BigRational::new(n.into(), 3.into()));
        //! assert_eq!(solution.as_array(), &expected);
        //!
        //! // Keep the exact solution until the caller explicitly opts into rounding.
        //! assert_matches!(
        //!     solution.try_to_f64(),
        //!     Err(LaError::Unrepresentable {
        //!         index: Some(0),
        //!         reason: UnrepresentableReason::RequiresRounding,
        //!         ..
        //!     })
        //! );
        //! let rounded = solution.to_rounded_f64()?;
        //! assert_eq!(rounded.as_array(), &[1.0 / 3.0, 2.0 / 3.0, 1.0, 4.0 / 3.0, 5.0 / 3.0]);
        //! # Ok(())
        //! # }
        //! ```
        //!
        //! # Rational dimension dispatch
        //!
        //! [`try_with_rational_matrix!`](crate::try_with_rational_matrix) selects a
        //! concrete `RationalMatrix<N>` for dimensions 0 through
        //! [`MAX_RATIONAL_MATRIX_DISPATCH_DIM`](crate::MAX_RATIONAL_MATRIX_DISPATCH_DIM)
        //! (8). Larger dimensions return [`LaError::UnsupportedDimension`](crate::LaError::UnsupportedDimension),
        //! converted through `From<LaError>` into the closure's declared error type.
        //! The macro preserves the const-generic representation.
        //!
        //! Rational constructors include `try_from_rows` / `try_new` and
        //! `try_from_fn`; `as_rows` / `as_array` and `get` borrow their stored
        //! values, while `into_rows` / `into_array` return the owned arrays.
        //!
        //! # Adaptive determinant filtering
        //!
        //! When you need a definitive sign over the stored entries, call
        //! [`Matrix::det_sign_exact`](crate::Matrix::det_sign_exact) directly.
        //! For D ≤ 5 it applies the [strict filter](crate::guide::adaptive)
        //! once. An inconclusive result or a range failure goes straight
        //! to [`BigInt`](crate::BigInt) arithmetic. The integer core uses
        //! direct expansions through D = 4 and Bareiss elimination from D = 5.
        //!
        //! The stored entries are finite, so the method can always return a
        //! sign. The nearly singular example below has a positive determinant
        //! even though the floating-point filter cannot certify it.
        //!
        //! ```rust
        //! use la_stack::prelude::*;
        //!
        //! fn main() -> Result<(), LaError> {
        //!     let identity = Matrix::<3>::identity();
        //!     assert_eq!(identity.det_sign_exact(), DeterminantSign::Positive);
        //!
        //!     let near = Matrix::try_from_rows([[1.0, 1.0], [1.0, 1.0 + f64::EPSILON]])?;
        //!     assert_eq!(near.det_sign_exact(), DeterminantSign::Positive);
        //!
        //!     // A zero determinant cannot pass the f64 sign filter, so this exercises
        //!     // the exact fallback.
        //!     let singular = Matrix::<3>::try_from_rows([
        //!         [1.0, 2.0, 3.0],
        //!         [4.0, 5.0, 6.0],
        //!         [7.0, 8.0, 9.0],
        //!     ])?;
        //!     assert_eq!(singular.det_sign_exact(), DeterminantSign::Zero);
        //!
        //!     // The f64 filter overflows for this finite matrix, but the exact fallback
        //!     // still resolves its positive determinant sign.
        //!     let big = f64::MAX / 2.0;
        //!     let overflowing = Matrix::<3>::try_from_rows([
        //!         [0.0, 0.0, 1.0],
        //!         [big, 0.0, 1.0],
        //!         [0.0, big, 1.0],
        //!     ])?;
        //!     assert_eq!(overflowing.det_sign_exact(), DeterminantSign::Positive);
        //!
        //!     Ok(())
        //! }
        //! ```
    }
}
mod angle;
mod column_basis;
mod determinant {
    //! Binary64 determinants and sign certificates. Fixed-size replay is
    //! available without the optional arbitrary-precision backend.

    mod certificate;
    mod det5;
    mod direct;
    mod replay;
    mod scaled_product;

    pub use certificate::{DeterminantSign, DeterminantWithErrorBound};
    pub(crate) use replay::{SignedDet, WORDS as REPLAY_WORDS, replay};
    pub(crate) use scaled_product::diagonal_determinant;
}
mod error;
#[cfg(feature = "exact")]
mod exact {
    //! Exact arithmetic over the finite binary64 values stored in
    //! [`Matrix`](crate::Matrix) and [`Vector`](crate::Vector). Each value is
    //! lifted without loss. Information rounded away before construction
    //! cannot be recovered.
    //!
    //! The constructors establish finiteness. Decomposition relies on that
    //! proof, and the determinant and solve paths share integer elimination.
    //! Exact results support strict and rounded conversion to binary64.

    mod bareiss;
    mod conversion;
    mod decomposition;
    mod determinant;
    mod modular;
    mod solve;
    #[cfg(test)]
    mod test_support;

    pub use conversion::ExactF64Conversion;
    pub(crate) use conversion::shifted_magnitude_to_u64;
    pub(crate) use determinant::det_big_int;
    pub(crate) use solve::solve_big_int;
}
mod gram;
mod interval;
mod ldlt;
mod lu;
mod matrix;
mod norm;
#[cfg(feature = "exact")]
mod polynomial;
#[cfg(feature = "exact")]
mod rational {
    //! Exact rational inputs. Matrices and vectors store canonical coefficients
    //! without a binary64 round trip. General solves clear row denominators
    //! and share the integer solver with [`crate::Matrix::solve_exact`].
    //! See the [row-clearing construction](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#exact-arithmetic-over-rational-inputs)
    //! and REFERENCES.md \[7\], \[12\] and \[25\].

    mod fraction;
    mod gcd;
    mod matrix;
    mod vector;

    pub(crate) use fraction::{
        add_reduced, multiply_reduced, reduced_fraction, try_canonicalize_rational,
    };
    pub use matrix::RationalMatrix;
    pub use vector::{RationalVector, rational_dot};
}
mod rounding;
mod solve {
    //! Binary64 linear solves and nearest-even rounding of exact determinant ratios.

    mod direct;
    mod quotient;
}
mod tolerance;
mod vector;

// ---------------------------------------------------------------------------
// Error-bound constants for `Matrix::det_direct_with_errbound()`.
//
// For `D ∈ {2, 3, 4}`, `Matrix::det_direct()` evaluates the Leibniz expansion
// of the determinant as a tree of f64 multiplies and fused multiply-adds
// (FMAs).  When every rounded intermediate is normal or an exact structural
// zero, Shewchuk's error-analysis methodology (REFERENCES.md [8]) bounds the
// absolute error of that computation by
//
//     |det_direct(A) - det_exact(A)|  ≤  ERR_COEFF_D · p(|A|)
//
// where `p(|A|)` is the **absolute Leibniz sum**
//
//     p(|A|) = Σ_σ ∏ᵢ |A[i, σ(i)]|,
//
// i.e. exactly the combinatorial matrix permanent `perm(|A|)`. The
// implementation evaluates the corresponding fixed-size expansion in f64, so
// the computed `permanent` value used by the bound may itself be rounded even
// though the mathematical quantity above is exact.
//
// The longest rounding paths in the determinant and permanent have lengths
// k = 2, 5, and 9. With EPS = 2^-52, gamma_k = k*EPS / (1 - k*EPS) bounds
// their accumulated relative perturbations. Each exactly representable
// coefficient satisfies c >= gamma_k / ((1 - EPS)*(1 - gamma_k)), including
// possible downward rounding of both the permanent and the final product.
// See docs/mathematical_basis.md, "Derivation of the returned determinant
// bound", for the full argument and the underflow assumptions.
//
// The paired API applies these coefficients with default features. Callers
// composing a custom filter can apply them to a precomputed permanent.
// With `exact`, `Matrix::det_sign_exact()` reuses the same paired result.
// ---------------------------------------------------------------------------

const EPS: f64 = f64::EPSILON; // 2^-52

/// Absolute error coefficient for [`Matrix::<2>::det_direct`](crate::Matrix::det_direct).
///
/// This constant is not a caller-tuned tolerance. It is the dimension-specific
/// multiplier that turns the matrix's absolute Leibniz sum into a conservative
/// bound on floating-point roundoff in the closed-form 2×2 determinant formula.
///
/// For a 2×2 matrix `A = [[a, b], [c, d]]` under the range conditions below,
///
/// ```text
/// |A.det_direct() - det_exact(A)|  ≤  ERR_COEFF_2 · (|a·d| + |b·c|)
/// ```
///
/// `det_direct` evaluates `a·d - b·c` as one multiply followed by one FMA
/// (2 rounding events on the longest path). The permanent also has a
/// two-event path. The coefficient covers both trees and the final rounded
/// multiplication; see the
/// [returned-bound derivation](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#derivation-of-the-returned-determinant-bound).
/// The analysis follows Shewchuk's framework and the binary64 arithmetic
/// model. See the [error analysis references](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#absolute-error-bound-for-closed-form-determinants)
/// \[8-11\].
///
/// Prefer [`Matrix::det_direct_with_errbound`] for the estimate and bound.
/// The [adaptive guide](guide::adaptive) shows how to certify a nonzero sign
/// without applying the coefficient manually.
///
/// # Custom filters
///
/// Check the range of **every operation** in the determinant, the absolute
/// Leibniz sum (permanent), and the final coefficient multiplication.
/// The analysis assumes finite normal results or proven exact zeros.
/// A rounded zero alone cannot rule out underflow. A cofactor in the
/// permanent can underflow even when the diagonal determinant stays normal.
/// If those conditions or the stated rounding depths cannot be established,
/// treat the filter as inconclusive. Use the paired API or an exact fallback.
///
/// # Examples
/// ```
/// use la_stack::{prelude::*, ERR_COEFF_2};
///
/// # fn main() -> Result<(), LaError> {
/// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
/// let det = m.det_direct()?;
/// assert_eq!(det, Some(-2.0));
/// // For this 2×2 example, compute the permanent explicitly.
/// let p = (1.0_f64 * 4.0).abs() + (2.0_f64 * 3.0).abs();
/// let bound = ERR_COEFF_2 * p;
/// // The f64 sign is provably correct without exact arithmetic.
/// assert_eq!(det.map(|value| value.abs() > bound), Some(true));
/// # Ok(())
/// # }
/// ```
pub const ERR_COEFF_2: f64 = (16.0 * EPS).mul_add(EPS, 3.0 * EPS);

/// Absolute error coefficient for [`Matrix::<3>::det_direct`](crate::Matrix::det_direct).
///
/// This constant is not a caller-tuned tolerance. It is the dimension-specific
/// multiplier that turns the matrix's absolute Leibniz sum into a conservative
/// bound on floating-point roundoff in the closed-form 3×3 determinant formula.
///
/// For a 3×3 matrix `A` under the [custom filter conditions](ERR_COEFF_2#custom-filters)
/// on the determinant, permanent and final bound multiplication,
///
/// ```text
/// |A.det_direct() - det_exact(A)|  ≤  ERR_COEFF_3 · p(|A|)
/// ```
///
/// where `p(|A|)` is the sum of the absolute products over all six
/// permutations. In a cofactor expansion of this permanent, add both
/// products in each 2×2 minor and add all three outer terms.
/// For example, duplicate positive rows give a zero exact determinant
/// and a strictly positive permanent.
/// For triangular matrices, `det_direct` uses a scaled diagonal product
/// and the permanent reduces to its absolute magnitude. Otherwise it uses
/// three 2×2 FMA minors combined by a nested FMA. The determinant and permanent each have at most five rounding events
/// per monomial; `8·EPS + 64·EPS²` also covers rounding the permanent and final
/// bound product. See [`ERR_COEFF_2`] for the derivation link and
/// the [analysis framework](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#absolute-error-bound-for-closed-form-determinants)
/// \[8-11\].
///
/// Prefer
/// [`Matrix::det_direct_with_errbound`](crate::Matrix::det_direct_with_errbound)
/// for typical use. See [`ERR_COEFF_2`] for a custom filter.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
/// # fn main() -> Result<(), LaError> {
/// let e = 2.0_f64.powi(-27);
/// let row = [1.0 + e, 1.0 - e, 1.0];
/// let a = Matrix::try_from_rows([[1.0; 3], row, row])?;
/// let estimate = a.det_direct_with_errbound()?;
/// // The duplicate rows give an exact determinant of zero. The rounded
/// // estimate is nonzero, but the absolute Leibniz sum covers its error.
/// assert_eq!(estimate.map(DeterminantWithErrorBound::determinant), Some(-2.0_f64.powi(-54)));
/// assert!(estimate.is_some_and(|e| e.determinant().abs() <= e.absolute_error_bound()));
/// assert_eq!(estimate.and_then(DeterminantWithErrorBound::certified_nonzero_sign), None);
/// # Ok(())
/// # }
/// ```
pub const ERR_COEFF_3: f64 = (64.0 * EPS).mul_add(EPS, 8.0 * EPS);

/// Absolute error coefficient for [`Matrix::<4>::det_direct`](crate::Matrix::det_direct).
///
/// This constant is not a caller-tuned tolerance. It is the dimension-specific
/// multiplier that turns the matrix's absolute Leibniz sum into a conservative
/// bound on floating-point roundoff in the closed-form 4×4 determinant formula.
///
/// For a 4×4 matrix `A` under the [custom filter conditions](ERR_COEFF_2#custom-filters)
/// on the determinant, permanent and final bound multiplication,
///
/// ```text
/// |A.det_direct() - det_exact(A)|  ≤  ERR_COEFF_4 · p(|A|)
/// ```
///
/// where `p(|A|)` is the absolute Leibniz sum. For triangular matrices,
/// `det_direct` uses a scaled diagonal product and the permanent reduces
/// to its absolute magnitude. Otherwise the determinant uses four nested
/// 3×3 cofactors, sharing their six 2×2 minors when
/// every coefficient in the first two rows is non-zero, and reduces them with
/// an FMA row combination. Dense and sparse trees each have at most nine
/// rounding events per monomial, as does the permanent tree. The coefficient
/// `12·EPS + 128·EPS²` also covers rounding the permanent and final bound
/// product. See [`ERR_COEFF_2`] for the derivation and the
/// [analysis framework](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#absolute-error-bound-for-closed-form-determinants)
/// \[8-11\].
///
/// Prefer
/// [`Matrix::det_direct_with_errbound`](crate::Matrix::det_direct_with_errbound)
/// for typical use. See [`ERR_COEFF_2`] for a custom filter.
///
/// # Examples
/// For a diagonal matrix only one permutation contributes to the permanent.
///
/// ```
/// use la_stack::{prelude::*, ERR_COEFF_4};
///
/// # fn main() -> Result<(), LaError> {
/// let a = Matrix::try_from_rows([
///     [2.0, 0.0, 0.0, 0.0],
///     [0.0, 3.0, 0.0, 0.0],
///     [0.0, 0.0, 4.0, 0.0],
///     [0.0, 0.0, 0.0, -5.0],
/// ])?;
/// let pair = a.det_direct_with_errbound()?;
/// let bound = pair.map(DeterminantWithErrorBound::absolute_error_bound);
/// assert_eq!(bound, Some(ERR_COEFF_4 * 120.0));
/// # Ok(())
/// # }
/// ```
pub const ERR_COEFF_4: f64 = (128.0 * EPS).mul_add(EPS, 12.0 * EPS);

/// Largest dimension supported by [`try_with_stack_matrix!`].
///
/// The crate can represent `Matrix<D>` for any compile-time `D`, but runtime
/// dispatch must enumerate a finite set of concrete stack types.  Dimensions
/// `0..=7` cover downstream geometric predicate matrices while keeping the
/// dispatch surface explicit.
pub const MAX_STACK_MATRIX_DISPATCH_DIM: usize = 7;

/// Largest dimension supported by [`try_with_rational_matrix!`] with the `exact` feature.
///
/// This bound covers exact downstream geometric systems through dimension 8
/// while keeping runtime-to-const dispatch explicit and available on stable
/// Rust.
#[cfg(feature = "exact")]
#[cfg_attr(docsrs, doc(cfg(feature = "exact")))]
pub const MAX_RATIONAL_MATRIX_DISPATCH_DIM: usize = 8;

pub use angle::VectorAngle;
pub use column_basis::{ColumnBasis, column_basis};
pub use determinant::{DeterminantSign, DeterminantWithErrorBound};
pub use error::{
    ArithmeticOperation, FactorizationKind, IntervalBound, InvalidToleranceReason, LaError,
    NonFiniteLocation, NonFiniteOrigin, Operand, PolynomialWork, PositiveSemidefiniteViolation,
    SingularityReason, UnrepresentableReason,
};
pub use gram::gram_matrix;
pub use interval::{Interval, IntervalDeterminantSign, IntervalMatrix, MAX_INTERVAL_MATRIX_DIM};
pub use ldlt::Ldlt;
pub use lu::Lu;
pub use matrix::Matrix;
pub use norm::{NormFactors, norm_factors};
pub use tolerance::{DEFAULT_SINGULAR_TOL, Tolerance};
pub use vector::{ScalarWithErrorBound, Vector};

#[cfg(feature = "exact")]
#[cfg_attr(docsrs, doc(cfg(feature = "exact")))]
pub use {
    exact::ExactF64Conversion,
    num_bigint::BigInt,
    num_rational::BigRational,
    num_traits::{FromPrimitive, Signed, ToPrimitive},
    polynomial::{
        MAX_POLYNOMIAL_MATRIX_DIM, PolynomialDeterminantBudget, SparsePolynomial,
        polynomial_determinant,
    },
    rational::{RationalMatrix, RationalVector, rational_dot},
};

/// Fallibly dispatch a runtime dimension to a concrete stack-allocated matrix.
///
/// The macro creates a zero matrix with type `Matrix<N>` for the selected
/// runtime dimension `N`, then evaluates the supplied closure body.  Supported
/// runtime dimensions run from `0` through [`MAX_STACK_MATRIX_DISPATCH_DIM`].
/// The body may mutate or consume captured values. It is not evaluated for
/// unsupported dimensions.
/// Unsupported dimensions return
/// `Err(LaError::UnsupportedDimension { requested, max })` converted with
/// `From<LaError>`, so downstream crates can use their own public error type.
///
/// # Errors
/// Returns [`LaError::UnsupportedDimension`] (converted through `From<LaError>`)
/// when the requested runtime dimension is greater than
/// [`MAX_STACK_MATRIX_DISPATCH_DIM`].  The closure body may return any other
/// error representable by its declared `Result` type.
///
/// # Examples
/// ```
/// use la_stack::{LaError, try_with_stack_matrix};
///
/// # fn main() -> Result<(), LaError> {
/// let requested = 2usize;
/// let det = try_with_stack_matrix!(requested, |mut m| -> Result<f64, LaError> {
///     m.set(0, 0, 1.0)?;
///     m.set(1, 1, 1.0)?;
///     m.det()
/// })?;
///
/// assert_eq!(det, 1.0);
/// # Ok(())
/// # }
/// ```
#[macro_export]
macro_rules! try_with_stack_matrix {
    ($dim:expr, |$binding:pat_param| -> $ret:ty $body:block $(,)?) => {
        $crate::try_with_stack_matrix!(@dispatch Matrix, MAX_STACK_MATRIX_DISPATCH_DIM,
            [0, 1, 2, 3, 4, 5, 6, 7], $dim, |$binding| -> $ret $body)
    };
    // Share the expansion across matrix types. A pattern keeps both `m` and
    // `mut m` intact while the typed closure allows consuming captures.
    (@dispatch $matrix:ident, $max:ident, [$($d:literal),+],
        $dim:expr, |$binding:pat_param| -> $ret:ty $body:block
    ) => {{
        let requested: usize = $dim;
        match requested {
            $($d => {
                let mut __la_stack_body = |$binding: $crate::$matrix<$d>| -> $ret { $body };
                __la_stack_body($crate::$matrix::<$d>::zero())
            },)+
            _ => ::core::result::Result::Err(::core::convert::From::from(
                $crate::LaError::unsupported_dimension(requested, $crate::$max),
            )),
        }
    }};
}

/// Fallibly dispatch a runtime dimension to a concrete interval matrix.
///
/// The macro creates a zero [`IntervalMatrix`] with the selected const-generic
/// dimension, then evaluates the closure body. Supported dimensions run from
/// `0` through [`MAX_INTERVAL_MATRIX_DIM`]. Unsupported dimensions return
/// [`LaError::UnsupportedDimension`] converted through `From<LaError>`.
/// The body may mutate or consume captured values. It is not evaluated for
/// unsupported dimensions.
///
/// # Errors
/// Returns [`LaError::UnsupportedDimension`] (converted through
/// `From<LaError>`) when the requested dimension is greater than
/// [`MAX_INTERVAL_MATRIX_DIM`]. The closure body may return any other error
/// representable by its declared `Result` type.
///
/// # Examples
/// ```
/// use la_stack::{Interval, IntervalDeterminantSign, LaError, try_with_interval_matrix};
///
/// # fn main() -> Result<(), LaError> {
/// let requested = 3usize;
/// let sign = try_with_interval_matrix!(requested, |mut matrix| -> Result<
///     IntervalDeterminantSign,
///     LaError,
/// > {
///     for index in 0..requested {
///         matrix.set(index, index, Interval::ONE)?;
///     }
///     matrix.det_sign()
/// })?;
/// assert_eq!(sign, IntervalDeterminantSign::Positive);
/// # Ok(())
/// # }
/// ```
#[macro_export]
macro_rules! try_with_interval_matrix {
    ($dim:expr, |$binding:pat_param| -> $ret:ty $body:block $(,)?) => {
        $crate::try_with_stack_matrix!(@dispatch IntervalMatrix, MAX_INTERVAL_MATRIX_DIM,
            [0, 1, 2, 3, 4, 5, 6, 7], $dim, |$binding| -> $ret $body)
    };
}

/// Dispatch a runtime dimension to a fixed-size rational matrix.
///
/// Requires the `exact` Cargo feature.
///
/// The macro creates a zero [`RationalMatrix`] with the selected const-generic
/// dimension, then evaluates the supplied closure body. Dimensions `0..=8` are
/// supported on stable Rust. The closure may fill the matrix through
/// [`RationalMatrix::set`] or replace it with a value built by
/// [`RationalMatrix::try_from_fn`].
/// The body may mutate or consume captured values. It is not evaluated for
/// unsupported dimensions.
///
/// # Errors
/// Returns [`LaError::UnsupportedDimension`] (converted through
/// `From<LaError>`) when the requested dimension is greater than
/// [`MAX_RATIONAL_MATRIX_DISPATCH_DIM`]. The closure body may return any other
/// error representable by its declared `Result` type.
///
/// # Examples
/// ```
/// use la_stack::{BigRational, DeterminantSign, LaError, try_with_rational_matrix};
///
/// # fn main() -> Result<(), LaError> {
/// let requested = 3usize;
/// let sign = try_with_rational_matrix!(requested, |mut matrix| -> Result<
///     DeterminantSign,
///     LaError,
/// > {
///     for index in 0..requested {
///         matrix.set(index, index, BigRational::ONE)?;
///     }
///     Ok(matrix.det_sign())
/// })?;
/// assert_eq!(sign, DeterminantSign::Positive);
/// # Ok(())
/// # }
/// ```
#[cfg(feature = "exact")]
#[cfg_attr(docsrs, doc(cfg(feature = "exact")))]
#[macro_export]
macro_rules! try_with_rational_matrix {
    ($dim:expr, |$binding:pat_param| -> $ret:ty $body:block $(,)?) => {
        $crate::try_with_stack_matrix!(@dispatch RationalMatrix, MAX_RATIONAL_MATRIX_DISPATCH_DIM,
            [0, 1, 2, 3, 4, 5, 6, 7, 8], $dim, |$binding| -> $ret $body)
    };
}

/// Common imports for fixed-size linear algebra.
///
/// Use `la_stack::prelude::*` for the common set or import individual items
/// directly from `la_stack`. Both paths use the same Cargo features.
///
/// Start with [`Matrix`] and [`Vector`]. Use [`Lu`] or [`Ldlt`] for repeated
/// solves, [`gram_matrix`] for inner products, and [`column_basis`](fn@crate::column_basis)
/// for a provisional [`ColumnBasis`] of a rectangular array. Importing the
/// prelude also brings [`VectorAngle`] into scope for coordinate slices.
///
/// [`Tolerance`] and [`DEFAULT_SINGULAR_TOL`] control numerical pivot tests.
/// Match [`LaError`] and its typed reasons to distinguish input failures from
/// arithmetic failures. These diagnostics include [`PolynomialWork`] even
/// when the `exact` feature is disabled.
///
/// With default features, [`DeterminantWithErrorBound::certified_nonzero_sign`]
/// can establish a positive or negative [`DeterminantSign`]. For certified
/// vector reductions and interval arithmetic, see [`ScalarWithErrorBound`],
/// [`Interval`], and [`IntervalMatrix`]. Custom filters can import [`ERR_COEFF_2`],
/// [`ERR_COEFF_3`], and [`ERR_COEFF_4`] separately from the crate root.
///
/// [`try_with_stack_matrix!`] and [`try_with_interval_matrix!`] select a
/// fixed-size matrix from a runtime dimension.
#[cfg_attr(
    not(feature = "exact"),
    doc = "
Enable the `exact` feature to add rational inputs, checked conversions of
exact results, and sparse polynomial determinants to the prelude."
)]
#[cfg_attr(
    feature = "exact",
    doc = "
With the `exact` feature, use [`RationalMatrix`] and [`RationalVector`] for
rational inputs, [`rational_dot`] for slices, and [`try_with_rational_matrix!`]
for runtime dimensions. The prelude includes [`BigInt`], [`BigRational`],
[`FromPrimitive`], [`Signed`], and [`ToPrimitive`]. For checked binary64
output, choose [`ExactF64Conversion::try_to_f64`] or
[`ExactF64Conversion::to_rounded_f64`]. The general [`ToPrimitive::to_f64`]
conversion can round or return a non-finite result.

For [`SparsePolynomial`] entries, pass a [`PolynomialDeterminantBudget`]
to [`polynomial_determinant`]."
)]
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let edges = [Vector::try_new([2.0, 0.0, 0.0])?, Vector::try_new([1.0, 3.0, 0.0])?];
/// let gram = gram_matrix(&edges)?;
/// // The Gram determinant is the squared area of the parallelogram.
/// assert_eq!(gram.det()?, 36.0);
/// # Ok(())
/// # }
/// ```
pub mod prelude {
    pub use crate::{
        ArithmeticOperation, ColumnBasis, DEFAULT_SINGULAR_TOL, DeterminantSign,
        DeterminantWithErrorBound, FactorizationKind, Interval, IntervalBound,
        IntervalDeterminantSign, IntervalMatrix, InvalidToleranceReason, LaError, Ldlt, Lu,
        MAX_INTERVAL_MATRIX_DIM, MAX_STACK_MATRIX_DISPATCH_DIM, Matrix, NonFiniteLocation,
        NonFiniteOrigin, NormFactors, Operand, PolynomialWork, PositiveSemidefiniteViolation,
        ScalarWithErrorBound, SingularityReason, Tolerance, UnrepresentableReason, Vector,
        VectorAngle, column_basis, gram_matrix, norm_factors, try_with_interval_matrix,
        try_with_stack_matrix,
    };

    #[cfg(feature = "exact")]
    #[cfg_attr(docsrs, doc(cfg(feature = "exact")))]
    pub use crate::{
        BigInt, BigRational, ExactF64Conversion, FromPrimitive, MAX_POLYNOMIAL_MATRIX_DIM,
        MAX_RATIONAL_MATRIX_DISPATCH_DIM, PolynomialDeterminantBudget, RationalMatrix,
        RationalVector, Signed, SparsePolynomial, ToPrimitive, polynomial_determinant,
        rational_dot, try_with_rational_matrix,
    };
}

#[cfg(test)]
mod tests {
    use approx::assert_abs_diff_eq;
    use pastey::paste;

    use super::*;

    macro_rules! gen_stack_matrix_dispatch_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<try_with_stack_matrix_dispatches_ $d d>]() {
                    let requested = $d;
                    let dimension = try_with_stack_matrix!(requested, |m| -> Result<usize, LaError> {
                        Ok(m.as_rows().len())
                    });
                    assert_eq!(dimension, Ok($d));
                    let got = try_with_stack_matrix!(requested, |mut m| -> Result<usize, LaError> {
                        if let Some(last) = m.as_rows().len().checked_sub(1) {
                            m.set(last, last, f64::from($d))?;
                            assert_abs_diff_eq!(
                                m.try_get(last, last)?,
                                f64::from($d),
                                epsilon = 0.0
                            );
                        }
                        Ok(m.as_rows().len())
                    });

                    assert_eq!(got, Ok($d));
                }
            }
        };
    }

    gen_stack_matrix_dispatch_tests!(0);
    gen_stack_matrix_dispatch_tests!(1);
    gen_stack_matrix_dispatch_tests!(2);
    gen_stack_matrix_dispatch_tests!(3);
    gen_stack_matrix_dispatch_tests!(4);
    gen_stack_matrix_dispatch_tests!(5);
    gen_stack_matrix_dispatch_tests!(6);
    gen_stack_matrix_dispatch_tests!(7);

    macro_rules! gen_interval_matrix_dispatch_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<try_with_interval_matrix_dispatches_ $d d>]() {
                    let requested = $d;
                    let got = try_with_interval_matrix!(
                        requested,
                        |mut matrix| -> Result<IntervalDeterminantSign, LaError> {
                            let mut index = 0;
                            while index < $d {
                                matrix.set(index, index, Interval::ONE)?;
                                index += 1;
                            }
                            matrix.det_sign()
                        },
                    );

                    assert_eq!(got, Ok(IntervalDeterminantSign::Positive));
                }
            }
        };
    }

    gen_interval_matrix_dispatch_tests!(1);
    gen_interval_matrix_dispatch_tests!(2);
    gen_interval_matrix_dispatch_tests!(3);
    gen_interval_matrix_dispatch_tests!(4);
    gen_interval_matrix_dispatch_tests!(5);
    gen_interval_matrix_dispatch_tests!(6);
    gen_interval_matrix_dispatch_tests!(7);

    #[cfg(feature = "exact")]
    macro_rules! gen_rational_matrix_dispatch_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<try_with_rational_matrix_dispatches_ $d d>]() {
                    let requested = $d;
                    let got = try_with_rational_matrix!(
                        requested,
                        |mut matrix| -> Result<DeterminantSign, LaError> {
                            let mut index = 0;
                            while index < $d {
                                matrix.set(
                                    index,
                                    index,
                                    BigRational::from_integer(BigInt::from(1)),
                                )?;
                                index += 1;
                            }
                            Ok(matrix.det_sign())
                        },
                    );

                    assert_eq!(got, Ok(DeterminantSign::Positive));
                }
            }
        };
    }

    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(1);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(2);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(3);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(4);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(5);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(6);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(7);
    #[cfg(feature = "exact")]
    gen_rational_matrix_dispatch_tests!(8);

    #[cfg(feature = "exact")]
    #[test]
    fn try_with_rational_matrix_dispatches_zero_dimension() {
        let got = try_with_rational_matrix!(0usize, |matrix| -> Result<DeterminantSign, LaError> {
            Ok(matrix.det_sign())
        });

        assert_eq!(got, Ok(DeterminantSign::Positive));
    }

    #[test]
    fn try_with_stack_matrix_supports_zero_dimension() {
        let got = try_with_stack_matrix!(0usize, |m| -> Result<Option<f64>, LaError> {
            m.det_direct()
        });

        assert_eq!(got, Ok(Some(1.0)));
    }

    #[test]
    fn try_with_interval_matrix_supports_zero_dimension() {
        let got = try_with_interval_matrix!(0usize, |matrix| -> Result<
            IntervalDeterminantSign,
            LaError,
        > { matrix.det_sign() },);

        assert_eq!(got, Ok(IntervalDeterminantSign::Positive));
    }

    #[test]
    fn try_with_stack_matrix_evaluates_dimension_once() {
        let mut evaluations = 0;
        let got = try_with_stack_matrix!(
            {
                evaluations += 1;
                2usize
            },
            |matrix| -> Result<f64, LaError> { matrix.try_get(1, 1) },
        );

        assert_eq!(evaluations, 1);
        assert_eq!(got, Ok(0.0));
    }

    #[test]
    fn try_with_interval_matrix_evaluates_dimension_once() {
        let mut evaluations = 0;
        let got = try_with_interval_matrix!(
            {
                evaluations += 1;
                2usize
            },
            |matrix| -> Result<Interval, LaError> { matrix.try_get(1, 1) },
        );

        assert_eq!(evaluations, 1);
        assert_eq!(got, Ok(Interval::ZERO));
    }

    #[test]
    fn try_with_stack_matrix_reports_unsupported_dimension() {
        let got = try_with_stack_matrix!(8usize, |m| -> Result<f64, LaError> { m.det() });

        assert_eq!(
            got,
            Err(LaError::UnsupportedDimension {
                requested: 8,
                max: MAX_STACK_MATRIX_DISPATCH_DIM,
            })
        );
    }

    #[test]
    fn try_with_interval_matrix_reports_unsupported_dimension() {
        let got = try_with_interval_matrix!(8usize, |matrix| -> Result<
            IntervalDeterminantSign,
            LaError,
        > { matrix.det_sign() },);

        assert_eq!(
            got,
            Err(LaError::UnsupportedDimension {
                requested: 8,
                max: MAX_INTERVAL_MATRIX_DIM,
            })
        );
    }

    #[derive(Debug, PartialEq)]
    struct DownstreamError(LaError);

    impl From<LaError> for DownstreamError {
        fn from(err: LaError) -> Self {
            Self(err)
        }
    }

    #[test]
    fn try_with_stack_matrix_converts_unsupported_dimension_error() {
        let got = try_with_stack_matrix!(9usize, |m| -> Result<usize, DownstreamError> {
            assert_abs_diff_eq!(m.norm_inf()?, 0.0, epsilon = 0.0);
            Ok(0)
        });

        assert_eq!(
            got,
            Err(DownstreamError(LaError::UnsupportedDimension {
                requested: 9,
                max: MAX_STACK_MATRIX_DISPATCH_DIM,
            }))
        );
    }

    #[test]
    fn try_with_interval_matrix_converts_unsupported_dimension_error() {
        let got = try_with_interval_matrix!(8usize, |matrix| -> Result<
            IntervalDeterminantSign,
            DownstreamError,
        > { Ok(matrix.det_sign()?) },);

        assert_eq!(
            got,
            Err(DownstreamError(LaError::UnsupportedDimension {
                requested: 8,
                max: MAX_INTERVAL_MATRIX_DIM,
            }))
        );
    }

    #[cfg(feature = "exact")]
    #[test]
    fn try_with_rational_matrix_reports_unsupported_dimension() {
        let got = try_with_rational_matrix!(9usize, |matrix| -> Result<BigRational, LaError> {
            Ok(matrix.det())
        });

        assert_eq!(
            got,
            Err(LaError::UnsupportedDimension {
                requested: 9,
                max: MAX_RATIONAL_MATRIX_DISPATCH_DIM,
            })
        );
    }

    #[cfg(feature = "exact")]
    #[test]
    fn try_with_rational_matrix_converts_unsupported_dimension_error() {
        let got =
            try_with_rational_matrix!(9usize, |matrix| -> Result<BigRational, DownstreamError> {
                Ok(matrix.det())
            });

        assert_eq!(
            got,
            Err(DownstreamError(LaError::UnsupportedDimension {
                requested: 9,
                max: MAX_RATIONAL_MATRIX_DISPATCH_DIM,
            }))
        );
    }
}
