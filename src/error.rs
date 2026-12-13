#![forbid(unsafe_code)]

//! Typed error categories and helpers for linear algebra operations.

use core::fmt;

/// Arithmetic operation associated with a computation failure.
///
/// This identifies both non-finite intermediates/results through
/// [`NonFiniteOrigin::Computation`] and finite-endpoint range exhaustion through
/// [`LaError::IntervalRangeExhausted`].
///
/// # Examples
/// ```
/// use la_stack::ArithmeticOperation;
///
/// assert_eq!(ArithmeticOperation::LuSolve.to_string(), "LU solve");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ArithmeticOperation {
    /// Matrix infinity-norm calculation.
    MatrixInfinityNorm,
    /// Matrix symmetry validation.
    SymmetryCheck,
    /// LU factorization.
    LuFactorization,
    /// Rectangular numerical column-basis selection.
    ColumnBasis,
    /// LDLT factorization.
    LdltFactorization,
    /// Forward or backward substitution with an LU factorization.
    LuSolve,
    /// Forward, diagonal, or backward substitution with an LDLT factorization.
    LdltSolve,
    /// Determinant calculation.
    Determinant,
    /// Determinant error-bound calculation.
    DeterminantErrorBound,
    /// Outward-rounded interval addition.
    IntervalAddition,
    /// Exact-real subtraction enclosed by an outward-rounded interval.
    IntervalSubtraction,
    /// Outward-rounded interval multiplication.
    IntervalMultiplication,
    /// Outward-rounded interval reciprocal.
    IntervalReciprocal,
    /// Outward-rounded interval division.
    IntervalDivision,
    /// Interval Gaussian elimination and back substitution.
    IntervalSolve,
    /// Outward-rounded interval square.
    IntervalSquare,
    /// Division-free interval determinant calculation.
    IntervalDeterminant,
    /// Vector dot-product calculation.
    VectorDotProduct,
    /// `axis · (left - right)` without first rounding the vector difference.
    VectorDotDifference,
    /// Vector squared-norm calculation.
    VectorSquaredNorm,
    /// Overflow- and underflow-safe vector Euclidean-norm calculation.
    VectorNorm,
    /// Unsigned angle between two vectors.
    VectorAngle,
}

impl fmt::Display for ArithmeticOperation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::MatrixInfinityNorm => "matrix infinity norm",
            Self::SymmetryCheck => "symmetry check",
            Self::LuFactorization => "LU factorization",
            Self::ColumnBasis => "column basis selection",
            Self::LdltFactorization => "LDLT factorization",
            Self::LuSolve => "LU solve",
            Self::LdltSolve => "LDLT solve",
            Self::Determinant => "determinant",
            Self::DeterminantErrorBound => "determinant error bound",
            Self::IntervalAddition => "interval addition",
            Self::IntervalSubtraction => "interval subtraction",
            Self::IntervalMultiplication => "interval multiplication",
            Self::IntervalReciprocal => "interval reciprocal",
            Self::IntervalDivision => "interval division",
            Self::IntervalSolve => "interval solve",
            Self::IntervalSquare => "interval square",
            Self::IntervalDeterminant => "interval determinant",
            Self::VectorDotProduct => "vector dot product",
            Self::VectorDotDifference => "vector dot difference",
            Self::VectorSquaredNorm => "vector squared norm",
            Self::VectorNorm => "vector Euclidean norm",
            Self::VectorAngle => "vector angle",
        })
    }
}

/// Factorization whose pivot policy rejected a matrix as numerically singular.
///
/// # Examples
/// ```
/// use la_stack::FactorizationKind;
///
/// assert_eq!(FactorizationKind::Ldlt.to_string(), "LDLT");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FactorizationKind {
    /// LU factorization with partial pivoting.
    Lu,
    /// LDLT factorization without pivoting.
    Ldlt,
}

impl fmt::Display for FactorizationKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Lu => "LU",
            Self::Ldlt => "LDLT",
        })
    }
}

/// Reason a raw tolerance cannot become a [`crate::Tolerance`].
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// core::assert_matches!(
///     Tolerance::try_new(-1.0),
///     Err(LaError::InvalidTolerance {
///         reason: InvalidToleranceReason::Negative,
///         ..
///     })
/// );
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum InvalidToleranceReason {
    /// The tolerance is finite but negative.
    Negative,
    /// The tolerance is NaN or positive/negative infinity.
    NotFinite,
}

/// Endpoint of an interval constructor input.
///
/// [`crate::Interval::try_new`] identifies the offending endpoint in
/// [`NonFiniteLocation::IntervalBound`].
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// core::assert_matches!(
///     Interval::try_new(0.0, f64::INFINITY),
///     Err(LaError::NonFinite {
///         location: NonFiniteLocation::IntervalBound { bound: IntervalBound::Upper, .. },
///         origin: NonFiniteOrigin::Input, ..
///     })
/// );
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntervalBound {
    /// Lower endpoint.
    Lower,
    /// Upper endpoint.
    Upper,
}

/// Side of a binary operation that supplied an invalid input.
///
/// [`crate::Interval::try_from_subtraction`] reports a non-finite scalar in
/// [`NonFiniteLocation::IntervalOperand`]. [`crate::VectorAngle::angle`] reports
/// a non-finite coordinate in [`NonFiniteLocation::VectorOperandEntry`] or an
/// all-zero direction in [`LaError::ZeroVector`].
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// core::assert_matches!(
///     Interval::try_from_subtraction(f64::NAN, 1.0),
///     Err(LaError::NonFinite {
///         location: NonFiniteLocation::IntervalOperand { operand: Operand::Left, .. },
///         origin: NonFiniteOrigin::Input, ..
///     })
/// );
///
/// match [1.0, 0.0].as_slice().angle(&[0.0, -0.0]) {
///     Err(LaError::ZeroVector { operand, .. }) => {
///         assert_eq!(operand, Operand::Right);
///     }
///     _ => unreachable!("the right input is an all-zero vector"),
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Operand {
    /// Left operand (`self` for a method).
    Left,
    /// Right operand (the method argument).
    Right,
}

impl fmt::Display for Operand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Left => "left",
            Self::Right => "right",
        })
    }
}

/// Location at which a non-finite value was observed.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// match LaError::non_finite_input_matrix(1, 2) {
///     LaError::NonFinite {
///         location: NonFiniteLocation::MatrixCell { row, col, .. },
///         ..
///     } => assert_eq!((row, col), (1, 2)),
///     _ => unreachable!("constructor returns a matrix-cell location"),
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NonFiniteLocation {
    /// Raw coefficient supplied to a sparse polynomial constructor.
    #[non_exhaustive]
    PolynomialTerm {
        /// Zero-based position in the supplied term iterator.
        index: usize,
        /// Exponent supplied alongside the invalid coefficient.
        exponent: u128,
    },
    /// Cell `(row, col)` in matrix-shaped storage or computation.
    #[non_exhaustive]
    MatrixCell {
        /// Matrix row.
        row: usize,
        /// Matrix column.
        col: usize,
    },
    /// Entry in a vector input.
    #[non_exhaustive]
    VectorEntry {
        /// Vector index.
        index: usize,
    },
    /// Entry in one of two borrowed vector operands.
    #[non_exhaustive]
    VectorOperandEntry {
        /// Operand containing the non-finite coordinate.
        operand: Operand,
        /// Coordinate index within that operand.
        index: usize,
    },
    /// Indexed step in a factorization, solve, or reduction.
    #[non_exhaustive]
    Step {
        /// Step index.
        index: usize,
    },
    /// Endpoint supplied to an interval constructor.
    #[non_exhaustive]
    IntervalBound {
        /// Bound at which the non-finite value was observed.
        bound: IntervalBound,
    },
    /// Operand supplied to a binary scalar interval constructor.
    #[non_exhaustive]
    IntervalOperand {
        /// Operand at which the non-finite value was observed.
        operand: Operand,
    },
    /// Scalar value without a meaningful matrix or vector coordinate.
    Scalar,
}

/// Work category limited by a polynomial determinant budget.
///
/// Match the `work` field of [`LaError::PolynomialBudgetExceeded`] to identify
/// which limit to reconsider. The error type is available in every build.
/// Computing a polynomial determinant requires the `exact` feature.
#[cfg_attr(
    feature = "exact",
    doc = "
# Examples
```
use la_stack::prelude::*;

# fn main() -> Result<(), LaError> {
let one = SparsePolynomial::try_from_terms([(0, BigRational::from_integer(1.into()))])?;
let budget = PolynomialDeterminantBudget { max_subset_transitions: 1, max_term_products: 0 };
core::assert_matches!(
    polynomial_determinant(&[[one]], budget),
    Err(LaError::PolynomialBudgetExceeded {
        work: PolynomialWork::TermProducts, completed: 0, requested: 1, ..
    })
);
# Ok(())
# }
```"
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PolynomialWork {
    /// Complete structural column-subset transition envelope.
    SubsetTransitions,
    /// Individual nonzero rational coefficient-pair products.
    TermProducts,
}

impl fmt::Display for PolynomialWork {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::SubsetTransitions => "subset transitions",
            Self::TermProducts => "coefficient-pair products",
        })
    }
}

/// Provenance of a non-finite value.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// let err = LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant);
/// match err {
///     LaError::NonFinite {
///         origin: NonFiniteOrigin::Computation { operation, .. },
///         ..
///     } => assert_eq!(operation, ArithmeticOperation::Determinant),
///     _ => unreachable!("constructor preserves computation provenance"),
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NonFiniteOrigin {
    /// The caller supplied a non-finite input.
    Input,
    /// Finite inputs produced a non-finite arithmetic result.
    #[non_exhaustive]
    Computation {
        /// Operation that produced the value.
        operation: ArithmeticOperation,
    },
}

/// Computed LDLT condition that violates the no-pivot positive-semidefinite
/// factorization requirements.
///
/// These values are computed in binary64. They explain why LDLT rejected the
/// matrix, but do not prove that the stored matrix is exactly indefinite.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// match LaError::not_positive_semidefinite_negative(1, -3.0) {
///     LaError::NotPositiveSemidefinite {
///         violation: PositiveSemidefiniteViolation::NegativePivot { value, .. },
///         ..
///     } => assert_eq!(value, -3.0),
///     _ => unreachable!("constructor preserves the PSD violation"),
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PositiveSemidefiniteViolation {
    /// LDLT produced a strictly negative diagonal pivot.
    #[non_exhaustive]
    NegativePivot {
        /// Observed negative pivot value.
        value: f64,
    },
    /// A zero diagonal pivot still has a non-zero coupling below it.
    #[non_exhaustive]
    ZeroPivotCoupling {
        /// Row containing the non-zero coupling.
        row: usize,
        /// Observed coupling value.
        value: f64,
    },
}

/// Mathematical or numerical reason a matrix was classified as singular.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// match LaError::singular_numerical(1, FactorizationKind::Lu, 0.0, 1e-12) {
///     LaError::Singular {
///         reason: SingularityReason::Numerical { factorization, .. }, ..
///     } => assert_eq!(factorization, FactorizationKind::Lu),
///     _ => unreachable!("constructor preserves the singularity reason"),
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum SingularityReason {
    /// The algorithm proved that the pivot is exactly zero.
    Exact,
    /// A finite pivot was rejected by the factorization tolerance.
    #[non_exhaustive]
    Numerical {
        /// Factorization applying the tolerance policy.
        factorization: FactorizationKind,
        /// Absolute magnitude of the rejected pivot.
        pivot_magnitude: f64,
        /// Tolerance against which the magnitude was compared.
        tolerance: f64,
    },
}

/// Reason an exact result cannot satisfy an exact-to-`f64` conversion contract.
///
/// [`Self::RequiresRounding`] means the rejected value rounds to a finite
/// `f64`. For vectors, conversion stops at the first failing component.
/// Retrying with rounding can still return [`Self::NotFinite`] if a later
/// component overflows.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// let err = LaError::unrepresentable(None, UnrepresentableReason::RequiresRounding);
/// assert!(err.requires_rounding());
///
/// let err = LaError::unrepresentable(None, UnrepresentableReason::NotFinite);
/// assert_eq!(
///     err.unrepresentable_reason(),
///     Some(UnrepresentableReason::NotFinite)
/// );
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum UnrepresentableReason {
    /// A finite `f64` exists only after rounding, but the requested conversion
    /// requires an exact binary64 representation.
    RequiresRounding,
    /// Rounding cannot produce a finite `f64`. This also covers a raw rational
    /// with a zero denominator, including `0/0`.
    NotFinite,
}

/// Failures in input validation, arithmetic, factorization, or exact conversion.
///
/// Inspect [`NonFiniteOrigin`] and [`NonFiniteLocation`] to trace a
/// [`Self::NonFinite`] error. For [`Self::Singular`], [`SingularityReason`]
/// distinguishes exact singularity from a numerical pivot rejection.
///
/// This enum and each struct-style variant are `#[non_exhaustive]` so downstream
/// matches must retain a wildcard for future error categories and fields.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// // A small positive pivot can fail the tolerance test even when invertible.
/// let matrix = Matrix::try_from_rows([[1.0e-14]])?;
/// let tol = Tolerance::try_new(1.0e-12)?;
/// core::assert_matches!(
///     matrix.lu(tol),
///     Err(LaError::Singular {
///         pivot_col: 0,
///         reason: SingularityReason::Numerical {
///             factorization: FactorizationKind::Lu, ..
///         },
///         ..
///     })
/// );
///
/// match LaError::singular_exact(2) {
///     LaError::Singular {
///         pivot_col,
///         reason: SingularityReason::Exact,
///         ..
///     } => assert_eq!(pivot_col, 2),
///     _ => unreachable!("constructor returns an exact singularity"),
/// }
/// # Ok(())
/// # }
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum LaError {
    /// An exact polynomial determinant exceeded a caller-selected work limit.
    #[non_exhaustive]
    PolynomialBudgetExceeded {
        /// Work category that exhausted its limit.
        work: PolynomialWork,
        /// Caller-selected maximum for this category.
        limit: usize,
        /// Completed units of this category before the rejected request.
        completed: usize,
        /// Additional units rejected before performing their arithmetic.
        requested: usize,
    },
    /// A supplied polynomial term has a zero-based position beyond `usize::MAX`.
    #[non_exhaustive]
    PolynomialTermIndexOverflow {
        /// Exponent of the first term whose position cannot be represented.
        exponent: u128,
    },
    /// A polynomial product needs an exponent greater than `u128::MAX`.
    #[non_exhaustive]
    PolynomialExponentOverflow {
        /// Row of the matrix entry being multiplied into a partial determinant.
        row: usize,
        /// Column of that entry.
        col: usize,
        /// Partial determinant term's exponent.
        left: u128,
        /// Matrix entry term's exponent.
        right: u128,
    },
    /// Two vector operands have unequal ambient lengths.
    #[non_exhaustive]
    DimensionMismatch {
        /// Left operand length.
        left: usize,
        /// Right operand length.
        right: usize,
    },
    /// An operation requiring a direction received empty vector storage.
    EmptyVector,
    /// An operation requiring a direction received an all-zero vector.
    #[non_exhaustive]
    ZeroVector {
        /// Operand whose coordinates are all zero (of either sign).
        operand: Operand,
    },
    /// A matrix is exactly or numerically singular.
    #[non_exhaustive]
    Singular {
        /// Factorization column or step where a usable pivot was unavailable.
        pivot_col: usize,
        /// Typed reason for the singularity classification.
        reason: SingularityReason,
    },
    /// A caller input or arithmetic intermediate/result is NaN or infinite.
    /// Rational input validation also rejects a raw zero denominator here.
    #[non_exhaustive]
    NonFinite {
        /// Typed location of the value.
        location: NonFiniteLocation,
        /// Whether the value came from input or a particular computation.
        origin: NonFiniteOrigin,
    },
    /// An exact-real interval intermediate or result cannot be enclosed by
    /// finite binary64 endpoints.
    #[non_exhaustive]
    IntervalRangeExhausted {
        /// Operation whose mathematical intermediate or result exceeded the
        /// finite interval endpoint domain.
        operation: ArithmeticOperation,
    },
    /// A reciprocal or division received a divisor interval containing zero.
    /// No finite connected enclosure is supplied, including for `0 / [0, 0]`.
    #[non_exhaustive]
    IntervalZeroDivisor {
        /// Operation that rejected the divisor.
        operation: ArithmeticOperation,
        /// Divisor's lower endpoint.
        lower: f64,
        /// Divisor's upper endpoint.
        upper: f64,
    },
    /// Interval elimination could not certify a pivot separated from zero.
    /// This is inconclusive, even for point inputs; it never proves singularity.
    #[non_exhaustive]
    IntervalSolveInconclusive {
        /// First elimination column without a certified nonzero pivot.
        pivot_col: usize,
    },
    /// An exact result cannot satisfy the requested finite-`f64` conversion.
    #[non_exhaustive]
    Unrepresentable {
        /// Failed vector component, or `None` for a scalar result.
        index: Option<usize>,
        /// Reason the conversion contract cannot be satisfied.
        reason: UnrepresentableReason,
    },
    /// A finite interval's lower bound is greater than its upper bound.
    #[non_exhaustive]
    InvertedInterval {
        /// Rejected lower bound.
        lower: f64,
        /// Rejected upper bound.
        upper: f64,
    },
    /// Exact determinant scaling overflowed the internal exponent representation.
    #[non_exhaustive]
    DeterminantScaleOverflow {
        /// Matrix dimension `D`.
        dim: usize,
        /// Minimum decomposed binary64 exponent among non-zero entries.
        min_exponent: i32,
        /// Sum of row scale exponents that exceeded the `i32` range.
        /// Exact determinant methods always supply the sum. The two-argument
        /// [`LaError::determinant_scale_overflow`] constructor leaves it absent.
        total_exponent: Option<i64>,
    },
    /// A matrix algorithm or runtime dispatch helper does not support a dimension.
    #[non_exhaustive]
    UnsupportedDimension {
        /// Matrix dimension requested by the caller.
        requested: usize,
        /// Largest matrix dimension supported by the operation.
        max: usize,
    },
    /// A matrix index is outside the `D×D` storage domain.
    #[non_exhaustive]
    IndexOutOfBounds {
        /// Requested row.
        row: usize,
        /// Requested column.
        col: usize,
        /// Matrix dimension `D`; valid indices are less than this value.
        dim: usize,
    },
    /// A raw tolerance is negative or non-finite.
    #[non_exhaustive]
    InvalidTolerance {
        /// Raw value supplied by the caller.
        value: f64,
        /// Typed reason the value violates the tolerance invariant.
        reason: InvalidToleranceReason,
    },
    /// A matrix required to be symmetric has an asymmetric off-diagonal pair.
    #[non_exhaustive]
    Asymmetric {
        /// Row of the upper-triangular entry.
        row: usize,
        /// Column of the upper-triangular entry.
        col: usize,
        /// Matrix dimension `D`.
        dim: usize,
        /// Observed entry at `(row, col)`.
        upper: f64,
        /// Observed entry at `(col, row)`.
        lower: f64,
    },
    /// A computed LDLT pivot violates the no-pivot positive-semidefinite
    /// factorization requirements.
    ///
    /// This diagnoses a binary64 factorization rejection; it is not an exact
    /// certificate that the stored matrix is indefinite.
    #[non_exhaustive]
    NotPositiveSemidefinite {
        /// LDLT pivot column or step where the violation was detected.
        pivot_col: usize,
        /// Typed PSD-domain violation.
        violation: PositiveSemidefiniteViolation,
    },
}

impl LaError {
    /// Record [`SingularityReason::Exact`] in a [`LaError::Singular`] error.
    ///
    /// The caller must establish that no nonzero pivot remains in column
    /// `pivot_col`. This constructor performs no pivot check.
    #[inline]
    #[must_use]
    pub const fn singular_exact(pivot_col: usize) -> Self {
        Self::Singular {
            pivot_col,
            reason: SingularityReason::Exact,
        }
    }

    /// Construct a [`LaError::Singular`] error for a pivot rejected by a
    /// factorization tolerance, preserving the factorization, pivot magnitude,
    /// and tolerance in [`SingularityReason::Numerical`].
    #[inline]
    #[must_use]
    pub const fn singular_numerical(
        pivot_col: usize,
        factorization: FactorizationKind,
        pivot_magnitude: f64,
        tolerance: f64,
    ) -> Self {
        Self::Singular {
            pivot_col,
            reason: SingularityReason::Numerical {
                factorization,
                pivot_magnitude,
                tolerance,
            },
        }
    }

    /// Construct a [`LaError::NonFinite`] input error located at matrix cell
    /// `(row, col)`.
    #[inline]
    #[must_use]
    pub const fn non_finite_input_matrix(row: usize, col: usize) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::MatrixCell { row, col },
            origin: NonFiniteOrigin::Input,
        }
    }

    /// Construct a [`LaError::NonFinite`] input error located at vector entry
    /// `index`.
    #[inline]
    #[must_use]
    pub const fn non_finite_input_vector(index: usize) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::VectorEntry { index },
            origin: NonFiniteOrigin::Input,
        }
    }

    /// Construct a [`LaError::NonFinite`] input error for a scalar without an
    /// index or matrix coordinate.
    #[inline]
    #[must_use]
    pub const fn non_finite_input_scalar() -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::Scalar,
            origin: NonFiniteOrigin::Input,
        }
    }

    /// Construct a [`LaError::NonFinite`] input error for a specific interval
    /// endpoint.
    #[inline]
    #[must_use]
    pub const fn non_finite_input_interval_bound(bound: IntervalBound) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::IntervalBound { bound },
            origin: NonFiniteOrigin::Input,
        }
    }

    /// Construct a [`LaError::NonFinite`] input error for a specific binary
    /// scalar operand.
    #[inline]
    #[must_use]
    pub const fn non_finite_input_interval_operand(operand: Operand) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::IntervalOperand { operand },
            origin: NonFiniteOrigin::Input,
        }
    }

    /// Construct a [`LaError::NonFinite`] computation error at matrix cell
    /// `(row, col)`, retaining the originating `operation`.
    #[inline]
    #[must_use]
    pub const fn non_finite_computation_matrix(
        operation: ArithmeticOperation,
        row: usize,
        col: usize,
    ) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::MatrixCell { row, col },
            origin: NonFiniteOrigin::Computation { operation },
        }
    }

    /// Construct a [`LaError::NonFinite`] computation error at `index`,
    /// retaining the originating `operation`.
    #[inline]
    #[must_use]
    pub const fn non_finite_computation_step(operation: ArithmeticOperation, index: usize) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::Step { index },
            origin: NonFiniteOrigin::Computation { operation },
        }
    }

    /// Construct a scalar [`LaError::NonFinite`] computation error retaining
    /// the originating `operation`.
    #[inline]
    #[must_use]
    pub const fn non_finite_computation_scalar(operation: ArithmeticOperation) -> Self {
        Self::NonFinite {
            location: NonFiniteLocation::Scalar,
            origin: NonFiniteOrigin::Computation { operation },
        }
    }

    /// Construct an [`LaError::IntervalRangeExhausted`] failure retaining the
    /// responsible interval operation.
    #[inline]
    #[must_use]
    pub const fn interval_range_exhausted(operation: ArithmeticOperation) -> Self {
        Self::IntervalRangeExhausted { operation }
    }

    /// Construct a [`LaError::Unrepresentable`] conversion failure for a scalar
    /// (`index = None`) or vector component (`index = Some(_)`).
    #[inline]
    #[must_use]
    pub const fn unrepresentable(index: Option<usize>, reason: UnrepresentableReason) -> Self {
        Self::Unrepresentable { index, reason }
    }

    /// Construct a [`LaError::InvertedInterval`] error preserving both rejected
    /// finite bounds.
    #[inline]
    #[must_use]
    pub const fn inverted_interval(lower: f64, upper: f64) -> Self {
        Self::InvertedInterval { lower, upper }
    }

    /// Return the typed exact-to-`f64` conversion reason, or `None` for every
    /// other error variant.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// let reason = UnrepresentableReason::NotFinite;
    /// let error = LaError::unrepresentable(Some(2), reason);
    /// assert_eq!(error.unrepresentable_reason(), Some(reason));
    /// assert_eq!(LaError::singular_exact(0).unrepresentable_reason(), None);
    /// ```
    #[inline]
    #[must_use]
    pub const fn unrepresentable_reason(&self) -> Option<UnrepresentableReason> {
        match self {
            Self::Unrepresentable { reason, .. } => Some(*reason),
            _ => None,
        }
    }

    /// Return whether the failed conversion requires explicit rounding.
    ///
    /// [`UnrepresentableReason::RequiresRounding`] applies to the first failing
    /// component. A later component may still exceed the finite range.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// let error = LaError::unrepresentable(None, UnrepresentableReason::RequiresRounding);
    /// assert!(error.requires_rounding());
    /// assert!(!LaError::unrepresentable(None, UnrepresentableReason::NotFinite).requires_rounding());
    /// ```
    #[inline]
    #[must_use]
    pub const fn requires_rounding(&self) -> bool {
        matches!(
            self,
            Self::Unrepresentable {
                reason: UnrepresentableReason::RequiresRounding,
                ..
            }
        )
    }

    /// Construct a [`LaError::DeterminantScaleOverflow`] retaining the matrix
    /// dimension and minimum decomposed entry exponent when the row scale
    /// exponent sum is unavailable.
    #[inline]
    #[must_use]
    pub const fn determinant_scale_overflow(dim: usize, min_exponent: i32) -> Self {
        Self::DeterminantScaleOverflow {
            dim,
            min_exponent,
            total_exponent: None,
        }
    }

    /// Construct a [`LaError::UnsupportedDimension`] retaining the requested
    /// and maximum supported dimensions.
    #[inline]
    #[must_use]
    pub const fn unsupported_dimension(requested: usize, max: usize) -> Self {
        Self::UnsupportedDimension { requested, max }
    }

    /// Construct a [`LaError::IndexOutOfBounds`] retaining the requested matrix
    /// coordinates and dimension.
    #[inline]
    #[must_use]
    pub const fn index_out_of_bounds(row: usize, col: usize, dim: usize) -> Self {
        Self::IndexOutOfBounds { row, col, dim }
    }

    /// Retain the first unequal mirrored entries in an exact symmetry check.
    #[inline]
    #[must_use]
    pub const fn asymmetric(row: usize, col: usize, dim: usize, upper: f64, lower: f64) -> Self {
        Self::Asymmetric {
            row,
            col,
            dim,
            upper,
            lower,
        }
    }

    /// Construct a [`LaError::NotPositiveSemidefinite`] error for a computed
    /// negative LDLT diagonal pivot.
    #[inline]
    #[must_use]
    pub const fn not_positive_semidefinite_negative(pivot_col: usize, value: f64) -> Self {
        Self::NotPositiveSemidefinite {
            pivot_col,
            violation: PositiveSemidefiniteViolation::NegativePivot { value },
        }
    }

    /// Construct a [`LaError::NotPositiveSemidefinite`] error for a computed
    /// zero LDLT diagonal with a non-zero coupling at `row`, distinguishing the
    /// observed factorization violation from an uncoupled singular pivot.
    #[inline]
    #[must_use]
    pub const fn not_positive_semidefinite_zero_coupling(
        pivot_col: usize,
        row: usize,
        value: f64,
    ) -> Self {
        Self::NotPositiveSemidefinite {
            pivot_col,
            violation: PositiveSemidefiniteViolation::ZeroPivotCoupling { row, value },
        }
    }
}

/// Write the structured location portion of [`LaError::NonFinite`]'s public
/// display contract without allocating an intermediate string.
fn write_non_finite_location(
    f: &mut fmt::Formatter<'_>,
    location: NonFiniteLocation,
) -> fmt::Result {
    match location {
        NonFiniteLocation::PolynomialTerm { index, exponent } => {
            write!(f, "polynomial term {index} (exponent {exponent})")
        }
        NonFiniteLocation::MatrixCell { row, col } => {
            write!(f, "matrix cell ({row}, {col})")
        }
        NonFiniteLocation::VectorEntry { index } => write!(f, "vector entry {index}"),
        NonFiniteLocation::VectorOperandEntry { operand, index } => {
            write!(f, "{operand} vector entry {index}")
        }
        NonFiniteLocation::Step { index } => write!(f, "step {index}"),
        NonFiniteLocation::IntervalBound {
            bound: IntervalBound::Lower,
        } => f.write_str("interval lower bound"),
        NonFiniteLocation::IntervalBound {
            bound: IntervalBound::Upper,
        } => f.write_str("interval upper bound"),
        NonFiniteLocation::IntervalOperand { operand } => write!(f, "{operand} interval operand"),
        NonFiniteLocation::Scalar => f.write_str("scalar value"),
    }
}

/// Write a [`LaError::NonFinite`] message from its structured location and
/// origin while distinguishing scalar input from a computed scalar result.
fn write_non_finite(
    f: &mut fmt::Formatter<'_>,
    location: NonFiniteLocation,
    origin: NonFiniteOrigin,
) -> fmt::Result {
    match (location, origin) {
        (NonFiniteLocation::Scalar, NonFiniteOrigin::Input) => {
            f.write_str("non-finite scalar input")
        }
        (NonFiniteLocation::Scalar, NonFiniteOrigin::Computation { operation }) => {
            write!(f, "non-finite scalar result computed during {operation}")
        }
        (location, NonFiniteOrigin::Input) => {
            f.write_str("non-finite input value at ")?;
            write_non_finite_location(f, location)
        }
        (location, NonFiniteOrigin::Computation { operation }) => {
            write!(f, "non-finite value computed during {operation} at ")?;
            write_non_finite_location(f, location)
        }
    }
}

/// Write exact-conversion failures with their optional component context.
fn write_unrepresentable(
    f: &mut fmt::Formatter<'_>,
    index: Option<usize>,
    reason: UnrepresentableReason,
) -> fmt::Result {
    f.write_str(match reason {
        UnrepresentableReason::RequiresRounding => {
            "exact result requires rounding to fit finite f64"
        }
        UnrepresentableReason::NotFinite => {
            "exact result has no finite f64 representation after rounding"
        }
    })?;
    if let Some(index) = index {
        write!(f, " at index {index}")?;
    }
    Ok(())
}

fn write_determinant_scale_overflow(
    f: &mut fmt::Formatter<'_>,
    dim: usize,
    min_exponent: i32,
    total_exponent: Option<i64>,
) -> fmt::Result {
    write!(
        f,
        "exact determinant scale exponent overflows for dimension {dim} with minimum entry exponent {min_exponent}"
    )?;
    if let Some(total) = total_exponent {
        write!(f, " (row exponent sum {total} is outside the i32 range)")?;
    }
    Ok(())
}

fn write_singularity(
    f: &mut fmt::Formatter<'_>,
    pivot_col: usize,
    reason: SingularityReason,
) -> fmt::Result {
    match reason {
        SingularityReason::Exact => {
            write!(f, "matrix is exactly singular at pivot column {pivot_col}")
        }
        SingularityReason::Numerical {
            factorization,
            pivot_magnitude,
            tolerance,
        } => write!(
            f,
            "matrix is numerically singular during {factorization} factorization at pivot column {pivot_col}: pivot magnitude {pivot_magnitude} <= tolerance {tolerance}"
        ),
    }
}

impl fmt::Display for LaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::PolynomialBudgetExceeded {
                work,
                limit,
                completed,
                requested,
            } => write!(
                f,
                "polynomial determinant budget exceeded for {work}: limit {limit}, completed {completed}, requested {requested} more"
            ),
            Self::PolynomialTermIndexOverflow { exponent } => write!(
                f,
                "polynomial term index exceeds usize::MAX at exponent {exponent}"
            ),
            Self::PolynomialExponentOverflow {
                row,
                col,
                left,
                right,
            } => write!(
                f,
                "polynomial exponent overflow at matrix cell ({row}, {col}): {left} + {right} exceeds u128::MAX"
            ),
            Self::DimensionMismatch { left, right } => {
                write!(
                    f,
                    "vector dimension mismatch: left length {left}, right length {right}"
                )
            }
            Self::EmptyVector => f.write_str("an empty vector has no direction"),
            Self::ZeroVector { operand } => write!(f, "the {operand} zero vector has no direction"),
            Self::Singular { pivot_col, reason } => write_singularity(f, pivot_col, reason),
            Self::NonFinite { location, origin } => write_non_finite(f, location, origin),
            Self::IntervalRangeExhausted { operation } => write!(
                f,
                "exact-real intermediate or result of {operation} has no enclosure with finite binary64 endpoints"
            ),
            Self::IntervalZeroDivisor {
                operation,
                lower,
                upper,
            } => write!(
                f,
                "{operation} rejected divisor [{lower}, {upper}] because it contains zero"
            ),
            Self::IntervalSolveInconclusive { pivot_col } => write!(
                f,
                "interval solve is inconclusive at pivot column {pivot_col}; no pivot excludes zero"
            ),
            Self::Unrepresentable { index, reason } => write_unrepresentable(f, index, reason),
            Self::InvertedInterval { lower, upper } => write!(
                f,
                "invalid interval bounds [{lower}, {upper}]; expected lower <= upper"
            ),
            Self::DeterminantScaleOverflow {
                dim,
                min_exponent,
                total_exponent,
            } => write_determinant_scale_overflow(f, dim, min_exponent, total_exponent),
            Self::UnsupportedDimension { requested, max } => write!(
                f,
                "unsupported matrix dimension {requested}; maximum supported dimension is {max}"
            ),
            Self::IndexOutOfBounds { row, col, dim } => write!(
                f,
                "matrix index ({row}, {col}) is out of bounds for dimension {dim}"
            ),
            Self::InvalidTolerance {
                value,
                reason: InvalidToleranceReason::Negative,
            } => write!(f, "invalid tolerance {value}; expected value >= 0"),
            Self::InvalidTolerance {
                value,
                reason: InvalidToleranceReason::NotFinite,
            } => write!(f, "invalid tolerance {value}; expected a finite value"),
            Self::Asymmetric {
                row,
                col,
                dim,
                upper,
                lower,
            } => write!(
                f,
                "matrix is not symmetric for dimension {dim}: entry ({row}, {col}) = {upper} and entry ({col}, {row}) = {lower}"
            ),
            Self::NotPositiveSemidefinite {
                pivot_col,
                violation: PositiveSemidefiniteViolation::NegativePivot { value },
            } => write!(
                f,
                "LDLT rejected the matrix at pivot column {pivot_col}: computed diagonal value {value} < 0"
            ),
            Self::NotPositiveSemidefinite {
                pivot_col,
                violation: PositiveSemidefiniteViolation::ZeroPivotCoupling { row, value },
            } => write!(
                f,
                "LDLT rejected the matrix at pivot column {pivot_col}: computed zero diagonal has non-zero coupling at row {row} with value {value}"
            ),
        }
    }
}

impl std::error::Error for LaError {}

#[cfg(test)]
mod tests {
    use std::error::Error;

    use super::*;
    use crate::{MAX_STACK_MATRIX_DISPATCH_DIM, Tolerance};

    #[test]
    fn polynomial_errors_display_work_and_location_without_exact_feature() {
        assert_eq!(
            PolynomialWork::SubsetTransitions.to_string(),
            "subset transitions"
        );
        assert_eq!(
            PolynomialWork::TermProducts.to_string(),
            "coefficient-pair products"
        );
        assert_eq!(
            LaError::PolynomialBudgetExceeded {
                work: PolynomialWork::TermProducts,
                limit: 4,
                completed: 4,
                requested: 1,
            }
            .to_string(),
            "polynomial determinant budget exceeded for coefficient-pair products: limit 4, completed 4, requested 1 more"
        );
        assert_eq!(
            LaError::PolynomialTermIndexOverflow {
                exponent: u128::MAX
            }
            .to_string(),
            format!(
                "polynomial term index exceeds usize::MAX at exponent {}",
                u128::MAX
            )
        );
        assert_eq!(
            LaError::PolynomialExponentOverflow {
                row: 1,
                col: 2,
                left: u128::MAX,
                right: 1,
            }
            .to_string(),
            format!(
                "polynomial exponent overflow at matrix cell (1, 2): {} + 1 exceeds u128::MAX",
                u128::MAX
            )
        );
    }

    #[test]
    fn category_displays_are_concise() {
        assert_eq!(FactorizationKind::Lu.to_string(), "LU");
        assert_eq!(FactorizationKind::Ldlt.to_string(), "LDLT");
        assert_eq!(
            ArithmeticOperation::MatrixInfinityNorm.to_string(),
            "matrix infinity norm"
        );
        assert_eq!(
            ArithmeticOperation::SymmetryCheck.to_string(),
            "symmetry check"
        );
        assert_eq!(
            ArithmeticOperation::LuFactorization.to_string(),
            "LU factorization"
        );
        assert_eq!(
            ArithmeticOperation::LdltFactorization.to_string(),
            "LDLT factorization"
        );
        assert_eq!(ArithmeticOperation::LuSolve.to_string(), "LU solve");
        assert_eq!(ArithmeticOperation::LdltSolve.to_string(), "LDLT solve");
        assert_eq!(ArithmeticOperation::Determinant.to_string(), "determinant");
        assert_eq!(
            ArithmeticOperation::DeterminantErrorBound.to_string(),
            "determinant error bound"
        );
        assert_eq!(
            ArithmeticOperation::VectorDotProduct.to_string(),
            "vector dot product"
        );
        assert_eq!(
            ArithmeticOperation::VectorDotDifference.to_string(),
            "vector dot difference"
        );
        assert_eq!(
            ArithmeticOperation::VectorSquaredNorm.to_string(),
            "vector squared norm"
        );
        assert_eq!(
            ArithmeticOperation::VectorNorm.to_string(),
            "vector Euclidean norm"
        );
        assert_eq!(
            ArithmeticOperation::IntervalAddition.to_string(),
            "interval addition"
        );
        assert_eq!(
            ArithmeticOperation::IntervalSubtraction.to_string(),
            "interval subtraction"
        );
        assert_eq!(
            ArithmeticOperation::IntervalMultiplication.to_string(),
            "interval multiplication"
        );
        assert_eq!(
            ArithmeticOperation::IntervalSquare.to_string(),
            "interval square"
        );
        assert_eq!(
            ArithmeticOperation::IntervalDeterminant.to_string(),
            "interval determinant"
        );
    }

    #[test]
    fn singular_constructors_and_displays_preserve_reason() {
        let exact = LaError::singular_exact(3);
        assert_eq!(
            exact,
            LaError::Singular {
                pivot_col: 3,
                reason: SingularityReason::Exact,
            }
        );
        assert_eq!(
            exact.to_string(),
            "matrix is exactly singular at pivot column 3"
        );

        let numerical = LaError::singular_numerical(2, FactorizationKind::Lu, 1e-14, 1e-12);
        assert_eq!(
            numerical,
            LaError::Singular {
                pivot_col: 2,
                reason: SingularityReason::Numerical {
                    factorization: FactorizationKind::Lu,
                    pivot_magnitude: 1e-14,
                    tolerance: 1e-12,
                },
            }
        );
        assert_eq!(
            numerical.to_string(),
            "matrix is numerically singular during LU factorization at pivot column 2: pivot magnitude 0.00000000000001 <= tolerance 0.000000000001"
        );
    }

    #[test]
    fn non_finite_constructors_preserve_location_and_origin() {
        assert_eq!(
            LaError::non_finite_input_matrix(1, 2),
            LaError::NonFinite {
                location: NonFiniteLocation::MatrixCell { row: 1, col: 2 },
                origin: NonFiniteOrigin::Input,
            }
        );
        assert_eq!(
            LaError::non_finite_input_vector(3).to_string(),
            "non-finite input value at vector entry 3"
        );
        assert_eq!(
            LaError::non_finite_input_scalar().to_string(),
            "non-finite scalar input"
        );
        assert_eq!(
            LaError::non_finite_input_interval_bound(IntervalBound::Upper).to_string(),
            "non-finite input value at interval upper bound"
        );
        assert_eq!(
            LaError::non_finite_input_interval_bound(IntervalBound::Lower).to_string(),
            "non-finite input value at interval lower bound"
        );
        assert_eq!(
            LaError::non_finite_input_interval_operand(Operand::Left).to_string(),
            "non-finite input value at left interval operand"
        );
        assert_eq!(
            LaError::non_finite_input_interval_operand(Operand::Right).to_string(),
            "non-finite input value at right interval operand"
        );
        assert_eq!(
            LaError::non_finite_computation_matrix(ArithmeticOperation::LuFactorization, 2, 1)
                .to_string(),
            "non-finite value computed during LU factorization at matrix cell (2, 1)"
        );
        assert_eq!(
            LaError::non_finite_computation_step(ArithmeticOperation::LuSolve, 1).to_string(),
            "non-finite value computed during LU solve at step 1"
        );
        assert_eq!(
            LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant).to_string(),
            "non-finite scalar result computed during determinant"
        );
    }

    #[test]
    fn unrepresentable_helpers_preserve_recovery_reason() {
        let rounding = LaError::unrepresentable(Some(2), UnrepresentableReason::RequiresRounding);
        let scalar_rounding =
            LaError::unrepresentable(None, UnrepresentableReason::RequiresRounding);
        let indexed_not_finite =
            LaError::unrepresentable(Some(2), UnrepresentableReason::NotFinite);
        let not_finite = LaError::unrepresentable(None, UnrepresentableReason::NotFinite);
        assert_eq!(
            rounding.unrepresentable_reason(),
            Some(UnrepresentableReason::RequiresRounding)
        );
        assert!(rounding.requires_rounding());
        assert_eq!(
            rounding.to_string(),
            "exact result requires rounding to fit finite f64 at index 2"
        );
        assert_eq!(
            scalar_rounding.to_string(),
            "exact result requires rounding to fit finite f64"
        );
        assert_eq!(
            indexed_not_finite.to_string(),
            "exact result has no finite f64 representation after rounding at index 2"
        );
        assert_eq!(
            not_finite.to_string(),
            "exact result has no finite f64 representation after rounding"
        );
        assert!(!not_finite.requires_rounding());
        assert_eq!(LaError::singular_exact(0).unrepresentable_reason(), None);
    }

    #[test]
    fn exact_error_displays_propagate_writer_failure() {
        struct LimitedWrites {
            remaining: usize,
        }

        impl fmt::Write for LimitedWrites {
            fn write_str(&mut self, _: &str) -> fmt::Result {
                if self.remaining == 0 {
                    return Err(fmt::Error);
                }
                self.remaining -= 1;
                Ok(())
            }
        }

        let overflow = LaError::determinant_scale_overflow(3, -1074);
        assert_eq!(
            fmt::write(
                &mut LimitedWrites { remaining: 0 },
                format_args!("{overflow}")
            ),
            Err(fmt::Error)
        );

        for reason in [
            UnrepresentableReason::RequiresRounding,
            UnrepresentableReason::NotFinite,
        ] {
            for index in [None, Some(2)] {
                let error = LaError::unrepresentable(index, reason);
                for remaining in [0, 1] {
                    // One write accepts the base message, then rejects any
                    // optional index suffix. Zero rejects the base message.
                    let expected = if remaining == 1 && index.is_none() {
                        Ok(())
                    } else {
                        Err(fmt::Error)
                    };
                    assert_eq!(
                        fmt::write(&mut LimitedWrites { remaining }, format_args!("{error}")),
                        expected,
                        "reason={reason:?}, index={index:?}, remaining={remaining}"
                    );
                }
            }
        }
    }

    #[test]
    fn invalid_tolerance_messages_distinguish_negative_and_non_finite() {
        assert_eq!(
            Tolerance::try_new(-1.0).unwrap_err().to_string(),
            "invalid tolerance -1; expected value >= 0"
        );
        assert_eq!(
            Tolerance::try_new(f64::NEG_INFINITY)
                .unwrap_err()
                .to_string(),
            "invalid tolerance -inf; expected a finite value"
        );
    }

    #[test]
    fn inverted_interval_error_preserves_both_bounds() {
        let error = LaError::inverted_interval(2.0, 1.0);
        assert_eq!(
            error,
            LaError::InvertedInterval {
                lower: 2.0,
                upper: 1.0,
            }
        );
        assert_eq!(
            error.to_string(),
            "invalid interval bounds [2, 1]; expected lower <= upper"
        );
    }

    #[test]
    fn interval_range_error_preserves_operation() {
        let error = LaError::interval_range_exhausted(ArithmeticOperation::IntervalSquare);
        assert_eq!(
            error,
            LaError::IntervalRangeExhausted {
                operation: ArithmeticOperation::IntervalSquare,
            }
        );
        assert_eq!(
            error.to_string(),
            "exact-real intermediate or result of interval square has no enclosure with finite binary64 endpoints"
        );
    }

    #[test]
    fn asymmetric_error_retains_observed_values() {
        let err = LaError::asymmetric(0, 2, 3, 1.0, 1.5);
        assert_eq!(
            err,
            LaError::Asymmetric {
                row: 0,
                col: 2,
                dim: 3,
                upper: 1.0,
                lower: 1.5,
            }
        );
        assert_eq!(
            err.to_string(),
            "matrix is not symmetric for dimension 3: entry (0, 2) = 1 and entry (2, 0) = 1.5"
        );
    }

    #[test]
    fn positive_semidefinite_errors_preserve_distinct_violations() {
        assert_eq!(
            LaError::not_positive_semidefinite_negative(1, -3.0).to_string(),
            "LDLT rejected the matrix at pivot column 1: computed diagonal value -3 < 0"
        );
        assert_eq!(
            LaError::not_positive_semidefinite_zero_coupling(0, 1, 2.0).to_string(),
            "LDLT rejected the matrix at pivot column 0: computed zero diagonal has non-zero coupling at row 1 with value 2"
        );
    }

    #[test]
    fn remaining_helpers_and_displays_preserve_fields() {
        let error = LaError::determinant_scale_overflow(3, -1074);
        assert_eq!(
            error,
            LaError::DeterminantScaleOverflow {
                dim: 3,
                min_exponent: -1074,
                total_exponent: None,
            }
        );
        assert_eq!(
            error.to_string(),
            "exact determinant scale exponent overflows for dimension 3 with minimum entry exponent -1074"
        );
        assert_eq!(
            LaError::unsupported_dimension(8, MAX_STACK_MATRIX_DISPATCH_DIM).to_string(),
            "unsupported matrix dimension 8; maximum supported dimension is 7"
        );
        assert_eq!(
            LaError::index_out_of_bounds(3, 0, 3).to_string(),
            "matrix index (3, 0) is out of bounds for dimension 3"
        );
    }

    #[test]
    fn is_std_error_with_no_source() {
        let err = LaError::singular_exact(0);
        let error: &dyn Error = &err;
        assert!(error.source().is_none());
    }
}
