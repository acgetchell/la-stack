#![forbid(unsafe_code)]

//! One-shot LU and correctly rounded Cramer solves over finite binary64 matrices.

use crate::{LaError, Matrix, Tolerance, UnrepresentableReason, Vector, determinant::replay};

/// With the first k rows independent on the first k columns, a row extends
/// that basis exactly when its bordered minor is nonzero. If no row does,
/// column k is the first missing pivot. The full determinant is already zero.
/// See the [bordered minor argument](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#correctly-rounded-direct-solves).
const fn missing_pivot<const D: usize>(matrix: &Matrix<D>) -> usize {
    let mut rows = *matrix.as_rows();
    let mut k = 0;
    while k + 1 < D {
        let mut row = k;
        while row < D {
            rows.swap(k, row);
            if !replay(&rows, k + 1).is_zero() {
                break;
            }
            rows.swap(k, row);
            row += 1;
        }
        if row == D {
            break;
        }
        k += 1;
    }
    k
}

impl<const D: usize> Matrix<D> {
    /// Solve `Ax = b` for one right-hand side using
    /// [LU with partial pivoting](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#lu-decomposition-gaussian-elimination-with-partial-pivoting).
    ///
    /// The current dispatch uses [`Self::lu`] with zero pivot tolerance at
    /// every dimension. The solution is approximate and has no certified
    /// absolute error bound. Ill-conditioned systems can amplify rounding
    /// errors. Use [`Self::solve_direct`] through D = 5 for correct rounding,
    /// or keep the LU factors to choose a tolerance or solve several systems.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    /// # fn main() -> Result<(), LaError> {
    /// let a = Matrix::try_from_rows([[0.0, 2.0], [1.0, 3.0]])?;
    /// let b = Vector::try_new([4.0, 7.0])?;
    /// assert_eq!(a.solve(b)?.into_array(), [1.0, 2.0]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::Singular`] for a zero numerical pivot and
    /// [`LaError::NonFinite`] for non-finite factorization or substitution
    /// intermediates. A failed pivot need not imply exact singularity.
    #[inline]
    pub fn solve(self, b: Vector<D>) -> Result<Vector<D>, LaError> {
        self.lu(Tolerance::ZERO)?.solve(b)
    }

    /// Solve `Ax = b` at compile time or runtime through D = 5 without allocating.
    ///
    /// [Cramer's rule](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-26)
    /// gives `x[i] = det(Aᵢ) / det(A)`, where `Aᵢ` replaces column `i` of `A` with `b`.
    /// The solver keeps both determinants exact for the stored inputs and
    /// rounds each quotient once to the nearest binary64 value, ties to even.
    /// An exact zero becomes positive zero. A nonzero value retains its
    /// sign on underflow.
    /// Ill-conditioning can still amplify errors already present in the inputs.
    /// See the [rounding and stack bounds](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#correctly-rounded-direct-solves).
    ///
    /// Returns an empty solution for D = 0 and `Ok(None)` only for D > 5.
    /// For repeated right-hand sides, consider reusing a [pivoted LU](Self::lu)
    /// factorization for approximate solutions.
    ///
    /// # Examples
    /// ```
    /// use la_stack::{LaError, Matrix, Vector};
    ///
    /// const X: Result<Option<Vector<2>>, LaError> = {
    ///     let a = Matrix::try_from_rows([[0.0, 2.0], [3.0, 0.0]]);
    ///     let b = Vector::try_new([4.0, 1.0]);
    ///     match (a, b) {
    ///         (Ok(a), Ok(b)) => a.solve_direct(b),
    ///         (Err(err), _) | (_, Err(err)) => Err(err),
    ///     }
    /// };
    ///
    /// fn main() -> Result<(), LaError> {
    ///     assert_eq!(X?.map(Vector::into_array), Some([1.0 / 3.0, 2.0]));
    ///     Ok(())
    /// }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::Singular`] with [`crate::SingularityReason::Exact`]
    /// and the first missing pivot column (zero-based) for an exactly singular matrix.
    /// Returns [`LaError::Unrepresentable`] with [`UnrepresentableReason::NotFinite`]
    /// and the first component index whose rounded value would be infinite.
    pub const fn solve_direct(&self, b: Vector<D>) -> Result<Option<Vector<D>>, LaError> {
        if D > 5 {
            return Ok(None);
        }
        if D == 0 {
            return Ok(Some(b));
        }
        let denominator = replay(self.as_rows(), D);
        if denominator.is_zero() {
            return Err(LaError::singular_exact(missing_pivot(self)));
        }
        let mut solution = [0.0; D];
        let mut column = 0;
        while column < D {
            let mut rows = *self.as_rows();
            let mut i = 0;
            while i < D {
                rows[i][column] = b.as_array()[i];
                i += 1;
            }
            let numerator = replay(&rows, D);
            let Some(value) = numerator.rounded_quotient(&denominator) else {
                return Err(LaError::unrepresentable(
                    Some(column),
                    UnrepresentableReason::NotFinite,
                ));
            };
            solution[column] = value;
            column += 1;
        }
        match Vector::try_new(solution) {
            Ok(vector) => Ok(Some(vector)),
            Err(error) => Err(error),
        }
    }
}
